# What has been validated?

A historical calculation, a second numerical method and a real antenna give us three different comparisons. The distinction matters most when the methods agree with each other and both miss a measurement.

## Can both solvers do the job?

Yes on the [87 reference programs](../experiments/solvers/coverage.md) in the capability audit. Each method completed all 171 scheduled actions on the original wire intervals. The programs cover the [35 supported card names](cards.md), including all 33 from the fixed-column grammar plus `GH` and `PL` for free fields. Passing requires all the requested results, including fields, output files and restarts. A test of one card option does not establish every combination of options.

The [113-case replay](../experiments/solvers/README.md#replay-on-existing-inputs) checks execution order and reuse. Each of the 274 Galerkin actions agrees with a fresh calculation. Running NEC-2 through the same wire adapter, with the historical executor bypassed, reproduces its untimed listings and files. Some programs occur in both sets.

Both methods accepted 86 of the 87 programs when asked to split each wire interval in two. In the remaining program, two unconnected dipoles cross in the middle of their central intervals. Bisection would put endpoints at the crossing and create a joint. Both solvers rejected that mesh and completed the job with thirds. A change to the number of pieces can change what the numerical model treats as connected.

The [wire integration audit](../experiments/integration/paths.md) checks the Galerkin calculation against independent integrals. It covers 17 feed impedances, 27 geometry derivatives, junction charges and ground corrections. In the 1981 Guide 10 monopole case, the calculated feed impedance agrees with an independent integration of all 6,084 ordered soil interactions to within 2 × 10⁻⁸ Ω on the same mesh.

## Does it reproduce NEC-2?

Use the default `NEC2()` with the original cut locations for historical reproduction. The [reference builds](qualification.md) are the reconstructed January 1981 listing for fixed columns and NEC2DX for free fields. A program passes only when every applicable input profile passes. The checks cover behavior, physical quantities within prespecified limits, report structure and required external files. Both profiles run all ten manual examples.

| Development set | Programs passing | What it exercises |
| --- | ---: | --- |
| Smoke | 12 / 12 | Basic input, output and sweeps |
| Inventory | 138 / 150 | All 288 comparisons with usable reference data. Twelve guarded comparisons remain unverified. |
| Generated variants | 192 / 192 | Controlled changes to wire calculations |
| First public set | 104 / 105 | 186 program and profile pairs |
| Second public set | 80 / 82 | 142 pairs from other projects |
| Spot checks | 5 / 5 | Ten pairs on a small separate sample |

These are the [frozen development expectations](../compatibility/acceptance/check.md), measured again whenever the backend changes. Keep the sets separate. The two larger public sets influenced development after their first assessments. Their independent first results were 41/105 and 66/82 on older builds. **The independent 99% target remains open.** No personal models contribute to the public scores.

## A complete report comparison

For the [14-element Yagi](yagi.md), we ran the same [DK7ZB reconstruction](../examples/yagi-dk7zb.nec) and [rounded redesign](../examples/yagi-redesign.nec) through NEC-Neo and native Fortran NEC2DX. Each requested 41 frequencies in 250 kHz steps from 430 to 440 MHz, with a horizontal cut from 0° through 360° at 1° intervals. The last row repeats the forward direction.

**All 29,602 radiation pattern rows and all 82 feedpoint rows matched byte for byte.** Each listing had 31,150 lines. Outside the banner and timings, the only differences were the signs of zero-valued segment coordinates in the current table. There were 369 such rows on the original geometry and 246 on the redesign.

The lowest ratio of forward gain to the largest gain from 90° to 270° improved from 18.93 to 29.12 dB in NEC2DX. Both minima occurred at 440 MHz. The [design notes](yagi.md#what-changed-across-the-band) include realized gain, SWR and the cost at the lower end of the band. The research checkout has the [individual mesh and construction error checks](../experiments/design/README.md#rear-rejection-on-a-14-element-yagi). The two programs implement the same numerical method. Their agreement checks reproducibility. A [measurement comparison](#how-close-is-the-prediction-to-a-real-antenna) asks a different question.

On the [design optimized with construction errors](tolerances.md), all 14,801 pattern rows and 41 feed rows also matched. The current table had 328 signed-zero differences and two phase differences of 0.001° at 431 MHz. The [paired builds](../benchmarks/results/yagi_builds.csv) use the Fortran listing directly.

For the [extra gain margin](../examples/yagi-margin.nec) follow-up, all 41 feed rows and 14,800 of 14,801 pattern rows matched. At 436.25 MHz and 259° the θ field magnitude differed by one unit in the last printed place. All printed gains agreed. The current table had 328 signed-zero differences. In the full checkout, `tests/readme_reference.py` records the differing numerical fields.

### A smaller Yagi

We gave the [original](../examples/yagi-original.nec) and [trimmed](../examples/yagi-trimmed.nec) Yagi files to the native Fortran NEC2DX executable and NEC-Neo. Each listing has 6,615 lines. We set aside the program banner, 31 matrix timings and the final run time. That leaves 6,582 lines per design, including 2,263 pattern rows.

* For the **trimmed Yagi**, all 6,582 lines matched byte for byte, including line endings.
* For the **original Yagi**, 6,551 lines matched. At all 31 frequencies, one segment coordinate in the current table printed as `-0.0000` in NEC2DX and `0.0000` in NEC-Neo.

We used NEC2DX’s printed impedance and forward power gain to [calculate SWR and realized gain](../examples/README.md#read-the-plot) at all 31 frequencies. The trimmed Yagi’s worst SWR was 1.85:1 and its lowest forward realized gain was 7.09 dBi. Using the unrounded NEC-Neo results gives 1.85:1 and 7.08 dBi. The last digit changes because NEC2DX prints power gain to two decimal places. These are predictions for the same free-space model. See the [measurement comparison](#how-close-is-the-prediction-to-a-real-antenna) for other Yagis tested on a range.

### A quarter-wave vertical

The [vertical](../examples/vertical.nec) in the [worked examples](worked-examples.md) is a smaller direct check. We ran the free-field file through the native NEC2DX executable and through `nec-neo`, both from new directories. Both wrote 603 lines. The program banner, three matrix timing records and the final run time are the only differences. The other 598 lines agree exactly on this build, including the feedpoint data and all 273 pattern rows. This example is separate from the public scores. Other models can pass with small differences in printed values.

The [release verification](../compatibility/acceptance/evidence/rc1/README.md) records the build, the comparison and the commands to repeat it in the research checkout.

## What still differs?

Three programs in the public sets remain outside the acceptance limits.

* **Moxon with zero-length transmission line.** The historical reference emits a floating-point diagnostic and nonfinite data. NEC-Neo rejects the singular job.
* **Coastal soil.** Both historical ground generators reported underflow. The capture failed before the comparison. A [separate check](coastal-reference.md) reproduced the printed results but leaves the original failed measurement in place.
* **Network terminal with almost zero current.** Two currents near 10⁻¹⁵ A differ by about 2.9 × 10⁻¹⁹ A. Dividing by that current amplifies the difference beyond the [terminal impedance tolerance](qualification.md#two-remaining-failures). Both main feed impedances agree to printed precision.

The [backend scope](backend.md#current-scope) describes other input and execution limits. The historical saved file format requires NEC-2 on the original intervals. Use a matching solver to read its saved systems.

## How close is the prediction to a real antenna?

We ran each method on six existing Yagi reconstructions from [NBS Technical Note 688](https://doi.org/10.6028/NBS.TN.688). The measured and simulated gains are relative to a matched folded dipole at 400 MHz. Each simulation uses the same method for the array and its reference. The nominal decks assume free space and omit the boom, supporting structures and matching hardware. Some driver dimensions are reconstruction choices.

| Measurement | Range | NEC-2 | Galerkin |
| --- | ---: | ---: | ---: |
| Three elements, forward gain relative to the reference | 7.10 dB | 6.77 dB | 6.79 dB |
| Three elements, H-plane half-power beamwidth | 72° | 88.07° | 87.75° |
| Three elements, front to back | 8 dB | 14.47 dB | 14.31 dB |
| Five elements, forward gain relative to the reference | 9.20 dB | 8.97 dB | 8.97 dB |
| Five elements, H-plane half-power beamwidth | 56° | 57.21° | 56.89° |

On [all six arrays](../compatibility/validation/nbs.md), the methods both predict too little forward gain. The mean absolute differences are **0.266 dB for NEC-2** and **0.270 dB for Galerkin**. Their predictions differ by at most 0.019 dB, well below the 0.2 dB repeatability estimated for gain on the range. This experiment gives no basis for ranking the solvers. The larger beamwidth and front-to-back discrepancies are good reasons to check the actual quantity you plan to use.

## Beyond NEC-2

The Galerkin option changes how NEC-Neo tests the field equation on wires. The [routed doublet](../examples/README.md#routed-doublet) shows why this matters when a feed line bends close to another conductor. Halving the segment lengths changes the predicted input impedance by 41.26 Ω with NEC-2 and 1.18 Ω with Galerkin. The smaller change measures sensitivity to these cuts. Establishing accuracy takes a reference for the physical antenna.

The [Galerkin readiness guide](galerkin.md) describes what prevents a broader recommendation. The [physics study](../experiments/solvers/validation/README.md) repeats 235 historical probes, checks the single and paired open-cylinder references, and tests power at wire bends and patch contacts.

* **Feed lines.** Concentrating the same 97 segments at both ends of a 75 mm line reduced the largest sampled local power error from 12.86% to 0.46% at 7.2 MHz. Impedance moved by less than 0.1%.
* **Stepped diameters.** With `EK`, a single change of radius away from the feed gave a 17.31% discrepancy when we exchanged the two test ports. Both the ordinary kernel and the uniform-radius controls passed the reciprocity check.
* **Wire and surface junctions.** At the center of a conducting cube, changing just the top mesh moved impedance by up to 51%. Changing just the number of segments on the monopole moved it by at most 1.6% at fixed drive width.

The [research log](../compatibility/validation/log.md) draws on the [NEC-4 theory and NEC-5 validation manuals](../compatibility/validation/history.md). NEC-Neo keeps the original NEC-2 calculation available. It implements neither later code. The raw studies live in the research checkout.

## Can I trust an optimized design?

1. **Check the gradient** on a fixed mesh. The [Yagi example](../examples/optimize_yagi.py) varies five dimensions. The tests compare the derivative in each direction with centered changes of 10 μm.
2. **Check different cuts** on the initial and final designs. Keep the feed width and other physical dimensions fixed. The [mesh guide](meshing.md) shows a result that met a 1% study target and changed by 1.20% on a fresh mesh.
3. **Check power conservation** separately. For free space or perfect ground, [integrate the field](design.md#check-the-numerical-result-separately), add component losses and compare with accepted power. Converge the angular quadrature. A small residual is necessary but does not establish stability of impedance or local fields.
4. **Test the objective at additional frequencies and directions.** In the [five-parameter optimization](../examples/README.md#yagi-optimization), mean gain improves even as performance at the low end of the band drops.

The [wire integration study](../experiments/integration/README.md) shows how an earlier rule predicted the wrong sign for the reactance slope on close parallel wires. Galerkin now agrees with the independently integrated slope on those cuts. The [release guide](release.md) lists the commands used to reproduce the checks. The research checkout keeps the [verification records](../compatibility/acceptance/evidence/) for each tested build.
