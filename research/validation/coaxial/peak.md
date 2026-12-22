# Resistance at the upper reactance zero

The [height comparison](height.md) asks where the reactance passes
through zero. A reference plane error can move that point. At the
height on the solid trace in [Brown and Woodward, Fig. 5](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=85),
would **any** length of the reported line allow both the zero and a
resistance consistent with the measurement?

## Two readings on the same antenna

Take every diameter common to the ten height stations and the individual
resistance curves in [Fig. 2](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=84).
These are 0.5°, 1° and 5°. Use the **maximum** of the measured resistance
curve as a ceiling for the resistance at the zero. The two heights need
not agree. The high-resistance branch is unambiguous at these three
stations. In each case, the resistance near the printed crossing
exceeds 300 Ω.

[Peak readings](peak.csv) are in pixels measured right and down in
the following crop of the [recorded scan](../documents.csv). Interpolate
between the two labeled levels at the horizontal location of the peak
to allow for the slight rotation of the grid. Round peaks to the
nearest 10 Ω and add a full minor grid interval of 20 Ω to the ceiling
as a reading allowance. This is a plotting allowance. The authors give
no comparable bound on measurement error.

```sh
pdftoppm -png -singlefile -f 84 -l 84 -scale-to 4000 \
    -x 185 -y 209 -W 1276 -H 1550 IRE-1945-04.pdf fig-2
```

## A line of any length

Use the line dimensions in [Fig. 1 and the text on p. 257](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83).
Assume lossless air inside. For characteristic impedance $Z_c$ and
phase constant $\beta$, translating a TEM reference plane by $l$
multiplies the voltage reflection by $e^{-2j\beta l}$. This preserves
its magnitude $\rho=|(Z-Z_c)/(Z+Z_c)|$. At a zero of reactance the
reflection is real. The negative sign gives $R\le Z_c$, inconsistent
with this part of Fig. 2. The positive sign requires

$$
R_+ = Z_c \frac{1+\rho}{1-\rho}, \qquad
Z_c = \frac{376.73}{2\pi}\log\frac{0.785}{0.25}.
$$

Take each saved prediction **at the height read from Fig. 5**. Allow
an independent translation for each model and diameter. Check both
the first and finer meshes wherever available. Compare $R_+$ with
the peak plus the allowance. Exceeding it is evidence against a
reference plane explanation for this nominal geometry. Falling below
it only passes a necessary condition. It does not show agreement.

This is a retrospective diagnostic on the existing calculations.
The peak and height come from the same measurements. They must not
count as independent validation experiments.

## Height sensitivity check

The nominal test exceeded the ceiling on three diameters for the disk,
one for the two infinite-plane Antsolve models and one for each wire
model. Before using that result, repeat the level 1 test for **all six
models and all three diameters** at the Fig. 5 height plus and minus
one electrical degree (13.88 mm). Keep the peak ceiling fixed. This
offset is one fifth of a vertical grid step. Compare the smallest of
the three sampled values against the ceiling. These are discrete
perturbations, not an enclosure over a continuous interval.

## Results

The line impedance is 68.61 Ω. Predictions below are the **resistances
that would be required** after translating each model to a zero of
reactance at the measured height. The first column of observations is
the peak read from Fig. 2. The next column is its upper allowance.
These are one-sided tests, so there is no "closest" model.

| Diameter | Fig. 2 peak | Ceiling | NEC-2 | OpenNEC | NEC-2 EK | Antsolve gap | Coax, plane | Coax, disk |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5° | 980 | 1,000 | 735 | 735 | 735 | 1,125 | 1,125 | 1,377 |
| 1° | 860 | 880 | 694 | 694 | 694 | 855 | 855 | 1,067 |
| 5° | 360 | 380 | 832 | 832 | 857 | 322 | 322 | 433 |

For the 0.5° rod the first [disk calculation](brown.csv) at the measured
height gives $1101-j550$ Ω. A line delay can rotate the reflection to
the positive real axis. The resulting 1,377 Ω would be about **397 Ω
above the entire measured resistance curve**. With the ±1° height
perturbations the required resistances are 1,369 to 1,384 Ω. Refining
the nominal solve changes the inferred resistance by less than 0.01 Ω.

* The disk exceeds the ceiling on all three diameters. Across the
  center and the two [neighboring heights](peak-edges.csv) the smallest
  excesses are 369, 179 and 46 Ω respectively.
* On the infinite plane the two Antsolve feeds differ by less than
  0.25 Ω in required resistance at all three centers. Both exceed
  the ceiling by at least 114 Ω on the thinnest cylinder. The two
  feeds give different reactances at that height.
* On the 5° rod both wire programs exceed the ceiling by at least
  444 Ω with 12 body segments. With 16 segments the nominal value
  rises to 1,114 Ω. The extended kernel gives 1,162 Ω on the finer
  segmentation.

None of the pass or fail classifications changes at the two offset
heights or on the finer nominal meshes that were run. A pure delay
cannot explain the excesses. The test leaves open errors in the
magnitude of the measured reflection, additional losses, a mismatched
transition, the screen environment and the conductor model. In
particular, the calculated disk has air below it. The laboratory
wire screen rested on soil.

## Reproduce

The [central calculations](peak.py) reuse the [wire and
gap](../expanded/replay.md) and [coaxial](README.md#reproduce)
readings. Use standard Python to check the saved values.

```sh
python -S -m research.validation.coaxial.peak
python -S -m unittest research.validation.coaxial.test_peak
```

For the extra 36 direct solves, set `ref` and `onec` as in the
[executable instructions](../expanded/replay.md#executables) and use
the Antsolve project environment.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.coaxial.peak_samples --native "$ref" "$onec" > peak-edges.csv
```
