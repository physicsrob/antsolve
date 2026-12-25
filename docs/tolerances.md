# Which cuts matter on a 70 cm Yagi?

Suppose you can cut the rods and drill the boom to within a millimetre. You have time to check two dimensions twice and get them within half a millimetre. **Which two?**

We used Antsolve in NEC-2 compatibility mode (`NEC2()`) to redesign
[Martin Steyer’s 14-element Yagi, DK7ZB](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm).
You can tell the two studies apart by the reflector. The
[compatibility redesign](../examples/yagi-redesign.nec) here uses
**337 mm**. The [default solver’s redesign](yagi.md#cut-list)
uses **339 mm**. Each has its own sensitivity to cutting errors.

For the compatibility design, start with the **lengths of directors 1 and 2**. They account for 67% of the local SWR sensitivity by the measure [below](#how-to-choose-two-dimensions). If you have yet to drill the boom, the second cut list gives you another option. We optimized it with construction errors present throughout the search.

## Two cut lists

Use one pair of columns all the way down the table. All dimensions are in **millimetres**. Measure each position from the reflector. A position error moves one element along the boom. It leaves both neighbours in place.

| Element | Redesign position | Redesign length | Robust position | Robust length |
| --- | ---: | ---: | ---: | ---: |
| Reflector | 0 fixed | 337 ±1 | 0 fixed | 338 ±1 |
| Driven | 145 ±1 | 338 ±1 | 150 ±1 | 340 ±1 |
| Director 1 | 194 ±1 | 315 ±0.5 | 188 ±1 | 315 ±1 |
| Director 2 | 334 ±1 | 302 ±0.5 | 321 ±1 | 302 ±1 |
| Director 3 | 576 ±1 | 290 ±1 | 573 ±1 | 289 ±1 |
| Director 4 | 852 ±1 | 288 ±1 | 847 ±1 | 290 ±1 |
| Director 5 | 1109 ±1 | 290 ±1 | 1095 ±1 | 289 ±1 |
| Director 6 | 1377 ±1 | 287 ±1 | 1387 ±1 | 284 ±1 |
| Director 7 | 1655 ±1 | 287 ±1 | 1665 ±1 | 290 ±1 |
| Director 8 | 1912 ±1 | 284 ±1 | 1909 ±1 | 288 ±1 |
| Director 9 | 2200 ±1 | 271 ±1 | 2202 ±1 | 276 ±1 |
| Director 10 | 2512 ±1 | 279 ±1 | 2502 ±1 | 281 ±1 |
| Director 11 | 2752 ±1 | 285 ±1 | 2741 ±1 | 283 ±1 |
| Director 12 | 2980 fixed | 265 ±1 | 2980 fixed | 259 ±1 |

Lengths are **tip to tip**. The driven element includes a fixed 12 mm feed gap. Cut two equal arms of **163 mm** for the redesign or **164 mm** for the robust design. A +1 mm error adds 0.5 mm to each arm. The ± values describe the errors we simulated. A particular build can still miss a target.

[Redesign deck](../examples/yagi-redesign.nec) · [Robust deck](../examples/yagi-robust.nec) · [Python example](../examples/yagi_tolerances.py)

## What happens if a cut is off?

At 435 MHz the redesign has an SWR of 1.278 and a front-to-rear ratio of 30.45 dB. We lengthened one director by 1 mm at a time and solved again. A longer director 2 improves the match. A longer director 7 costs **1.69 dB of rear rejection** with almost no change on an SWR meter.

| One change | SWR on 50 Ω | Front-to-rear |
| --- | ---: | ---: |
| Director 1, 316 mm | 1.382 | 31.38 dB |
| Director 2, 303 mm | 1.171 | 28.93 dB |
| Director 5, 291 mm | 1.322 | 29.67 dB |
| Director 7, 288 mm | 1.278 | 28.76 dB |

**A local slope can even point the wrong way over a millimetre.** On director 5 the gradient at 290 mm predicts a gain of 1.33 dB per millimetre. At 291 mm a lobe at 96° overtakes the one at 164° and rejection drops. The script solves each changed geometry and searches the rear sector again.

After [installation](../README.md#install-and-run-the-optimizer), work from the source directory and run the first command for the left cut list or the second for the right. Add `--csv` to either for the signed slopes and the effect of ±1 mm on **each** length and drilling position.

```sh
python examples/yagi_tolerances.py
python examples/yagi_tolerances.py --robust
python examples/yagi_tolerances.py --csv > cuts.csv
```

To check several actual errors together, edit a copy of the dimensions. This example lengthens director 2 by 0.6 mm and moves director 1 toward the reflector by 0.4 mm.

```python
from examples.yagi_tolerances import REDESIGN, at_435, yagi

mm = REDESIGN.clone()
mm[3] += 0.6
mm[15] -= 0.4
swr, front_to_rear_db, realized_dbi = at_435(mm, yagi.mesh(23))
```

At 435 MHz, Antsolve in compatibility mode and native Fortran NEC2DX
agree at the precision shown. With both errors present they give
**1.200 SWR, 29.49 dB front-to-rear and 16.61 dBi realized gain**.
The match improved while the strongest rear lobe got worse.

## How to choose two dimensions

Differentiate SWR at 430, 435 and 440 MHz with respect to the 14 tip-to-tip lengths and 12 interior positions. For each frequency, one backward pass gives all 26 slopes on a fixed mesh of 23 segments per element. For independent, equal-variance errors, the first-order contribution of each dimension to SWR variance is proportional to the square of its slope.

```python
from examples.yagi_tolerances import REDESIGN, swr_slopes, yagi

slopes = swr_slopes(REDESIGN, yagi.mesh(23))
score = slopes.square().sum(dim=0)
share = score / score.sum()
```

The length of director 1 contributes 49.7% of this total and director 2 contributes 17.3%. Halving their error bounds cuts their individual variances by three quarters. The linear model predicts a **50.3% reduction in summed SWR variance** over the three frequencies.

We checked the prediction [directly in Fortran](../examples/data/yagi_swr.csv) on 256 simulated builds. We calculated the sample variance of SWR at each frequency, then added the three variances.

| Lengths held to ±0.5 mm | Predicted sum | Fortran sum | Observed reduction |
| --- | ---: | ---: | ---: |
| None | 0.03357 | 0.03627 | — |
| Reflector and driven element | 0.03351 | 0.03600 | 0.7% |
| Directors 1 and 2 | 0.01670 | 0.01857 | **48.8%** |

For an error uniform on ±1 mm the variance is 1/3 mm². Multiply each score by the corresponding error variance, then add to get the predicted sum. The ranking applies to SWR on this geometry. For the rear pattern other directors matter.

## Designing for construction errors

We asked each simulated build to clear all three thresholds at **every** checked frequency from 430 to 440 MHz.

* At least **25 dB** between forward gain and the strongest rear lobe in the horizontal pattern.
* At least **16 dBi** forward realized gain, including mismatch to 50 Ω.
* **SWR ≤ 1.5** on 50 Ω.

Two searches started at the same rounded redesign. One evaluated the exact dimensions. The other averaged the same objective over those dimensions and ten perturbed versions. We rounded the answers to whole millimetres before evaluating either one in Fortran NEC2DX.

| Exact dimensions | Minimum front-to-rear | Minimum realized gain | Maximum SWR |
| --- | ---: | ---: | ---: |
| Starting redesign | 29.12 dB | 16.22 dBi | 1.29 |
| Refit at exact dimensions | 30.25 dB | 16.19 dBi | 1.29 |
| Refit with errors | 28.53 dB | 16.17 dBi | 1.16 |

### How often did each build pass?

We drew **256 fresh sets of errors** and used each set for every plan. Each length and interior position received its own uniform error from −1 to +1 mm. For the two tighter plans we halved the draws on the named lengths. We used Fortran NEC2DX at 41 frequencies in 250 kHz steps and checked the rear sector every degree.

**The refit with errors passed 241 of 256 builds.** The same search at exact dimensions passed 201. In the paired comparison the robust design recovered 48 and lost eight. Tightening two cuts on the starting design recovered 27 and lost one.

| Plan | Passed | Missed rear rejection | Missed gain | Missed SWR |
| --- | ---: | ---: | ---: | ---: |
| Redesign, all ±1 mm | 197 | 26 | 0 | 42 |
| Reflector and driven lengths ±0.5 mm | 196 | 27 | 0 | 42 |
| Directors 1 and 2 lengths ±0.5 mm | 223 | 22 | 0 | 12 |
| Refit at exact dimensions, all ±1 mm | 201 | 17 | 0 | 40 |
| Refit with errors, all ±1 mm | 241 | 15 | 1 | 1 |

One build can miss several limits. All 15 failures of the robust design missed the rear rejection target. An SWR test alone would have caught just one.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="figures/builds-narrow.svg">
  <img src="figures/builds.svg" alt="Peak SWR and minimum front-to-rear ratio for each of 256 builds per design. Solid dots pass. Open rings fail at least one requirement.">
</picture>
</p>

Each point is a build. The upper left region meets the SWR and pattern limits. A solid dot passes all three tests. The [individual results](../examples/data/yagi_builds.csv) include the gain check.

## Repeat the search

```sh
python examples/yagi_tolerances.py --optimize robust
python examples/yagi_tolerances.py --optimize nominal
```

Both use the NEC-2 compatibility solver and PyTorch L-BFGS with 26 iterations and a strong Wolfe line search. Each trial uses the [same three design frequencies and directions](yagi.md#how-the-optimizer-works) and 21 segments per element. Lengths can change by 6 mm and positions by 16 mm in either direction. The objective uses a smooth maximum of rear gain relative to forward gain with a scale of 0.8 dB. It adds 40 times the sum of squared realized gain shortfalls below 16.25 dBi and 30 times the sum of squared SWR excesses above 1.16.

The robust search uses five rows of 26 uniform errors from `numpy.random.default_rng(306)`, their negatives and a zero row. Holding them fixed keeps the line search repeatable. We chose the search settings on a separate pilot sample. The final check used `default_rng(20261220)` with 256 rows, lengths first. The [Fortran comparison](validation.md#a-complete-report-comparison) uses 23 segments per element. We classify each build from the printed gains and impedances before rounding derived SWR or realized gain for display.

## Where the result depends on the model

We repeated the **first 32** sets of errors with two other segment counts. Each cell counts builds that cleared all three limits over the 41 frequencies.

| Plan | 19 segments per element | 23 | 27 |
| --- | ---: | ---: | ---: |
| Redesign, all ±1 mm | 23 | 24 | 23 |
| Two tighter director lengths | 26 | 28 | 28 |
| Refit at exact dimensions | 21 | 25 | 22 |
| Refit with errors | 31 | 31 | 24 |

**The ranking changes on the finer mesh.** At 27 segments the refit with errors missed the gain limit in eight builds. Its nominal minimum realized gain fell from 16.17 dBi at 23 segments to 16.05 dBi at 27 in a check at 1 MHz intervals. The earlier Galerkin preview gave 16.03 dBi at 23 segments on that same grid. None of these comparisons establishes the true gain to a fraction of a decibel.

### What if gain needs more margin?

We raised the gain penalty threshold from 16.25 to 16.45 dBi and ran one more search. At 23 segments, the [new design](../examples/yagi-margin.nec) traded 0.44 dB of nominal rear rejection for 0.13 dB of minimum realized gain. The acceptance limits stayed the same.

On **32 fresh sets of errors**, we required each build to pass at all 41 frequencies on **all three meshes**. The starting redesign passed 18, two tighter director lengths passed 26, the first robust design passed 24 and **the one with extra gain margin passed 30**. Both of its failures missed rear rejection. This smaller follow-up uses a different sample from the 256-build comparison.

```sh
python examples/yagi_tolerances.py --margin
python examples/yagi_tolerances.py --optimize margin
```

### What else might change the result?

Real errors can be correlated. As a separate check we made every element 1 mm too long and left all positions correct. At 1 MHz intervals the starting design fell to 24.83 dB of minimum rear rejection and the robust design gave 26.09 dB. The nominal-only refit gave 26.49 dB.

Both cut lists use the [same free-space model](yagi.md#cut-list) with perfect 4 mm rods. Boom, mounts, feed line, choke, unequal driven arms and errors in the feed gap are outside the model. We have no prototype measurements.
