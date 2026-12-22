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
one for the two infinite-plane Modern models and one for each wire
model. Before using that result, repeat the level 1 test for **all six
models and all three diameters** at the Fig. 5 height plus and minus
one electrical degree (13.88 mm). Keep the peak ceiling fixed. This
offset is one fifth of a vertical grid step. Compare the smallest of
the three sampled values against the ceiling. These are discrete
perturbations, not an enclosure over a continuous interval.
