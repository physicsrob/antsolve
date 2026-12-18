# A quieter rear pattern for a 70 cm Yagi

A deep null at 180° is useful when you know exactly where the interference is coming from. Move the interferer off that bearing and the next lobe matters. For this design we want low response **everywhere behind the antenna**, from 90° to 270° in the horizontal pattern, across 430–440 MHz.

Our starting point is [DK7ZB’s 14-element, 50 Ω Yagi](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm). In the model it has 16.8 dBi forward realized gain and a 1.09:1 SWR at 435 MHz. We kept its 3 m boom and 4 mm rods. The change is a different set of lengths and drilling positions.

## Cut list

Run `python examples/yagi_rejection.py` from the source directory after [installation](../README.md#install-and-run-the-optimizer). The [script](../examples/yagi_rejection.py) starts at the published dimensions and prints the right-hand columns below. You can also run the [original geometry](../examples/yagi-dk7zb.nec) or the [redesign](../examples/yagi-redesign.nec) in a NEC-2 program.

All dimensions are in **millimetres**. Measure positions from the reflector and lengths from tip to tip. The driven element includes a 12 mm centre gap. The two arms of the redesign are **163 mm each**.

| Element | DK7ZB position | DK7ZB length | New position | New length |
| --- | ---: | ---: | ---: | ---: |
| Reflector | 0 | 336 | 0 | 337 |
| Driven | 140 | 324 | 145 | 338 |
| Director 1 | 198 | 306 | 194 | 315 |
| Director 2 | 355 | 301 | 334 | 302 |
| Director 3 | 585 | 295 | 576 | 290 |
| Director 4 | 840 | 292 | 852 | 288 |
| Director 5 | 1105 | 288 | 1109 | 290 |
| Director 6 | 1380 | 286 | 1377 | 287 |
| Director 7 | 1655 | 284 | 1655 | 287 |
| Director 8 | 1935 | 283 | 1912 | 284 |
| Director 9 | 2215 | 283 | 2200 | 271 |
| Director 10 | 2490 | 284 | 2512 | 279 |
| Director 11 | 2760 | 286 | 2752 | 285 |
| Director 12 | 2980 | 283 | 2980 | 265 |

We reconstructed the original from the 4 mm column of the published table. The [construction notes](https://dk7zb.darc.de/PVC-Yagis/PVC-details.htm) suggest 10–12 mm of insulation between the two driven halves. We used the same 12 mm voltage source span in both models. The vertical elements are perfect conductors in free space. The beam points along +x. The boom, mounts, feed line and choke are absent from the electrical model. These are simulated dimensions for that model. We haven’t measured a prototype.

If you can hold just two cuts to half a millimetre, start with the **first two directors**. The [tolerance study](tolerances.md) shows how to choose them, what a 1 mm error does to the pattern, and a second cut list for builders working to ±1 mm throughout.

## What changed across the band

The [Fortran NEC2DX comparison](validation.md#a-complete-report-comparison) used the rounded dimensions, 23 segments per element and a horizontal pattern every 250 kHz. Here are five of the 41 frequencies. Each pair goes from the original to the redesign.

| Frequency | Front-to-rear, dB | Forward realized gain, dBi | SWR on 50 Ω |
| ---: | ---: | ---: | ---: |
| 430 MHz | 22.77 → 29.58 | 16.52 → 16.22 | 1.20 → 1.26 |
| 432 MHz | 22.37 → 29.41 | 16.66 → 16.39 | 1.17 → 1.26 |
| 435 MHz | 22.08 → 30.45 | 16.80 → 16.57 | 1.09 → 1.28 |
| 438 MHz | 20.83 → 30.55 | 16.61 → 16.62 | 1.38 → 1.29 |
| 440 MHz | 18.93 → 29.12 | 15.96 → 16.54 | 1.88 → 1.27 |

At 435 MHz, **the match gets worse and rear rejection still improves by 8.37 dB**. Front-to-rear ratio is forward gain at 0° minus the largest gain from 90° through 270°, in dB. Mismatch cancels in this ratio. A simple 0° versus 180° check would miss a stronger off-axis lobe. We use the same sector for both designs.

The [figure](../README.md#suppress-the-rear-lobes-of-a-14-element-yagi) uses NEC-Neo’s unrounded results. Each polar trace has 0 dB forward and a floor at −40 dB. The [plot generator](figures/generate_rejection.py) draws one point per degree. To include the effect of mismatch on forward gain, compute `ρ = |(Z − 50)/(Z + 50)|` from the impedance in ohms. Add `10 log₁₀(1 − ρ²)` to the forward gain in dBi. Using printed Fortran quantities in the table can change the last digit by 0.01 dB.

## What gradients bought us

We timed two searches for a design with **at least 25 dB of rear rejection, at least 16 dBi of forward realized gain and SWR at most 1.5:1** at all three optimization frequencies. A trial evaluates one set of dimensions at all three frequencies. We check the unrounded values and stop the timer at the first qualifying trial, including any gradient calculation. These times cover the search up to that point, before rounding or the 41-frequency check.

| Required rejection | L-BFGS with gradients | COBYQA without gradients |
| ---: | ---: | ---: |
| 23 dB | 6 trials, 3.5 s | 90 trials, 15.5 s |
| 24 dB | 10 trials, 5.8 s | 119 trials, 20.5 s |
| 25 dB | 14 trials, 8.1 s | 142 trials, 24.4 s |

Both searches use the same starting geometry, 26 dimensionless variables, mesh, NEC-2 solver, sample points and objective. A backward pass costs extra time per trial. Here it supplied the derivatives for all 26 variables at once and reduced the total time to 25 dB by about two thirds. We checked every derivative against a centred difference of ±0.00001 in its variable at the starting geometry.

To repeat the [benchmark](../benchmarks/yagi_search.py), use Python 3.12 and install SciPy in the same environment. The antenna example itself needs only the regular NEC-Neo dependencies.

```sh
python -m pip install scipy==1.16.3
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python benchmarks/yagi_search.py
```

The [individual runs](../benchmarks/results/yagi_search.json) used Python 3.12.3, PyTorch 2.13.0, NumPy 2.5.5 and SciPy 1.16.3 on one performance core of an Intel Core Ultra 5 125H under Linux. We warmed both methods, alternated their order and took the median of five runs each. In preliminary runs, COBYQA took 203, 164 and 142 trials to reach 25 dB with initial trust radii of 0.1, 0.2 and 0.4 respectively. A radius of 1.0 had yet to reach it after 250 trials. We used 0.4 for the timings. These numbers compare these two optimizers on this antenna. We haven’t timed 4nec2.

## How the optimizer works

1. **Keep the span fixed.** The reflector and last director stay 2,980 mm apart. Each length can change by up to 20 mm. Each interior position can move up to 36% of its smaller original neighbouring gap. Applying `tanh` to the variables keeps elements in order. All variables start at zero.
2. **Solve at 430, 435 and 440 MHz.** Use 19 segments per element, including nine on either side of the one-segment feed. Keep the same 266 segments throughout the search. Sample the forward direction and every 3° from 90° to 180°. Mirror symmetry supplies the other half.
3. **Penalize strong rear lobes, poor matching and low gain.** The objective takes a smooth maximum of rear gain relative to forward gain across all sampled frequencies and angles. It uses `0.6 × logsumexp(relative_dB / 0.6)`. Add 30 times the sum of squared shortfalls below 16.45 dBi realized gain and 25 times the sum of squared SWR excesses above 1.28. These are soft penalties.
4. **Continue beyond the timing target.** PyTorch’s L-BFGS used 44 iterations and 48 trials including the line search. We rounded all dimensions to the nearest millimetre, then checked the design on 322 segments at 41 frequencies and 361 azimuths. On that grid the worst SWR was 1.29:1 and the lowest realized gain was 16.22 dBi.

## Changing the mesh

To see how much the result depends on segmentation, we repeated the two rounded designs at 1 MHz intervals. With 15, 19, 23 and 27 segments per element, Fortran NEC2DX gave minimum front-to-rear ratios of **29.40, 29.41, 29.12 and 28.89 dB** for the redesign. The original ranged from 18.77 to 19.51 dB. The experimental Galerkin solver on 23 segments per element gave 18.62 and 28.34 dB respectively.

## Cutting and drilling errors

We applied the same 32 sets of random errors to both cut lists. Each length and each interior position received an independent uniform error. NumPy’s `default_rng(20261218)` supplied 32 rows of 26 draws, lengths first, with the same draws scaled to each range. The end positions and feed gap stayed fixed. For each pair we computed the lowest front-to-rear ratio at 1 MHz intervals from 430 to 440 MHz in Fortran NEC2DX, then subtracted the original design’s minimum from the redesign’s minimum.

| Error range | Median advantage | Smallest advantage in the sample |
| ---: | ---: | ---: |
| ±0.5 mm | 9.16 dB | 7.38 dB |
| ±1.0 mm | 7.98 dB | 5.25 dB |

The ±1 mm sample also produced a worst SWR of 1.65:1 on the redesign. A particular build can fall outside the sample. Mounts and feed arrangements can shift the pattern too. The [verification notes](validation.md#a-complete-report-comparison) link to the individual checks in the research checkout.
