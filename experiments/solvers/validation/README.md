# Failure analysis of the earlier Galerkin solver

This is the development baseline. See the [Antsolve comparison](../default/README.md) for current results. The archived line model is available as `experiments.integration.study.LineControl` in this checkout.

The [readiness guide](../../../docs/galerkin.md) gives the recommendation. These experiments distinguish an inaccurate integral, an inadequate mesh and a model that misses the physical quantity of interest. The [protocol](protocol.md) separates initial tests from follow-ups chosen after seeing results. All geometries are public examples or explicit variations. No personal antenna enters the study.

The solver is the analytical `Galerkin()` from `ae0031e`. All calculations use CPU double precision. The [wire integration tests](../../integration/paths.md) address values and derivatives on a given mesh. These checks go further by varying the cuts and comparing with conservation laws, independent equations and measurements. Programs in this directory live only in the research checkout.

## Power at both ends of a feed line

A passive lossless bend has no source of real power. On the [50 mm doublet](../../../compatibility/validation/evidence/doublet.nec) at 7.1 MHz, the 25-segment calculation accepts **178.84127 µW**. The independent sphere integral differs by **0.81 pW**. A cube of half-side 0.5 m enclosing only the upper bends emits **60.78144 µW**, about **34%** of the input. Where does this discrepancy enter?

* [Integrate the exterior fields](../../galerkin/flux.md) over all six faces using ½ Re(E × H*) · n. Exclude the metal discs. Count outward power as positive and subtract accepted power if the source is inside.
* [Integrate the wire work](passive.py) on just the intervals inside the surface, using −½ Re ∫ I* Eₜ ds. Compute the field at each point from **all** the wires with a separate reduced-kernel field calculation. Subtract the same source work.

At the upper cube, the arms contribute **+72.97228 µW** and the line **−12.20640 µW**, giving **+60.76588 µW**. The discrepancy is already present when testing the solved currents on part of the wire. Over the entire wire the work matches the source within 2.31 × 10⁻¹⁰ µW across the 32 layouts. Integrated testing constrains work against the full basis functions. Cutting off a test inside a segment asks a different question.

Across [27 boxes](evidence/boxes.csv) the two estimates differed by at most 0.01856 µW. Raising surface and field orders from 16/12 to 24/18 changed the exterior estimates by at most 0.00000431 µW. The two estimates use different fields near metal. Near zero they can have opposite signs.

### Moving the cuts

Keep the arms at 10 m each, the line at 14 m, the radii at 1 mm and the 1 V bridge intact. The [line-work scan](evidence/passive.csv) uses seven half-sides at each end. With the same number of pieces, reducing segment lengths near the upper bends reduced the worst upper residual in all eight comparisons, but increased the worst drive residual in four. A follow-up kept the graded arms and put smaller pieces at **both ends** of each feeder conductor.

| Spacing and count | Largest upper residual, µW | Largest drive residual, µW | Change in impedance |
| --- | ---: | ---: | ---: |
| 50 mm, 97 | 31.234 → 0.393 | 1.725 → 0.465 | 0.104% |
| 50 mm, 193 | 17.371 → 0.103 | 2.168 → 0.033 | 0.069% |
| 100 mm, 97 | 10.964 → 0.144 | 1.270 → 0.506 | 0.087% |
| 100 mm, 193 | 4.421 → 0.069 | 0.993 → 0.036 | 0.058% |

Arrows show the change from uniform to both-end grading in absolute values. Coarser results include regressions. At 50 mm and 49 segments the drive residual grew from 1.090 to 1.892 µW. All impedance changes here and below use |Z₂ − Z₁| / max(|Z₁|, |Z₂|).

For 97 segments we also integrated the exterior flux at half-sides of 0.17 and 0.47 m, between the original box sizes. The largest absolute discrepancy across both ends fell from 30.454 to 0.452 µW at 50 mm and from 10.991 to 0.187 µW at 100 mm.

**Can a cubic box hide cancellation?** Yes. Select the largest absolute sum from all 49 combinations of the seven arm and feeder distances, separately for each 97-segment solution. The line calculation selected 0.15 m along the arms and 0.08 m along the feeder in all four cases. The [independent exterior calculation](evidence/rectangles.csv) gave **34.011 → 0.931 µW** at 50 mm and **11.154 → 0.589 µW** at 100 mm. Raising both integration orders changed the readings by less than 0.000010 µW. This selection challenges a particular cancellation. The maximum over all possible boundaries is unknown.

### A prediction on an asymmetric doublet

Before computing this geometry we [specified](protocol.md#check-the-mesh-observation-on-an-asymmetric-doublet) a prediction in commit `14d2a1a`. Grading at both ends should at least halve the worst local power discrepancy, using six fixed exterior boxes. The [new test](asymmetric.py) keeps 20 m of wire in the arms, now 11.5 m and 8.5 m, with a 75 mm line. Each number below is the largest absolute residual in the three boxes around that end, as a percentage of accepted power.

| Frequency | Segments | Upper, uniform → graded | Drive, uniform → graded | Impedance change |
| --- | ---: | ---: | ---: | ---: |
| 7.2 MHz | 97 | 12.861% → 0.456% | 0.998% → 0.362% | 0.096% |
| 7.2 MHz | 193 | 4.931% → 0.009% | 0.997% → 0.029% | 0.070% |
| 14.15 MHz | 97 | 13.400% → 0.466% | 1.000% → 0.362% | 0.074% |
| 14.15 MHz | 193 | 5.144% → 0.010% | 0.998% → 0.029% | 0.025% |

[All four comparisons](evidence/asymmetric.csv) met the prediction. Increasing both quadrature orders changed every residual by less than 0.000001 percentage point. Refining the graded mesh from 97 to 193 segments changed the worst residual by 3.4% of the improvement at 97 segments, below the proposed 25% screen at both frequencies. That refinement moved impedance by 0.108% and 0.063% respectively.

This is evidence for testing cut placement at both bends and terminals. It covers one additional geometry, two frequencies and six surfaces. The experiment has no independent impedance measurement. It does not change the solver or automate meshing.

## Straight wires

The [single-cylinder](../../galerkin/reference.md) and [paired-cylinder](../../galerkin/pair_reference.md) references solve for axial current on open cylindrical sheets, uniform around each circumference. The independent spectral calculation uses a different kernel and end condition from the installed wire equations. It omits end caps, practical feed hardware and circumferential current crowding. Errors here refer to that model.

Each conductor is 0.5 m long with radius 1 mm. The distributed voltage totals 1 V over the central 0.5/21 m. In the [results](evidence/straight.csv), `24/3` means 24 passive pieces on **each** arm and three across the drive. Both methods use the work current for this comparison. The `native_i` columns also keep the port current returned by each solver. For NEC-2 that samples the centers of the driven pieces.

| Dipole, range over seven frequencies | NEC-2 | Galerkin |
| --- | ---: | ---: |
| Impedance error at 24/3 | 1.123–1.533% | 0.404–0.646% |
| Change from 24/3 to 37/3 | 1.971–2.617% | 0.296–0.477% |
| Move a cut by the drive at 24/3 | 2.906–3.587% | 0.00069–0.032% |
| Change from 64/6 to 128/12 | 0.163–0.521% | 0.309–0.501% |
| Impedance error at 128/12 | 1.169–1.813% | 1.332–2.125% |

The ranking reverses at all seven frequencies between the first and last comparisons. Errors use |Z − Zref| / |Zref|. The finest passive pieces are only 1.86 radii long. The [end-condition experiment](../../galerkin/rims.md) shows why changing just the test functions cannot resolve that regime.

In the [parallel pair](../../../benchmarks/models/parallel_lines.nec), keep the cuts on the upper passive wire aligned with those on the lower driven wire. At 10 mm spacing and 299.792458 MHz the spectral reference is 0.307822 + j9.300020 Ω.

| Pieces per arm / drive | 10/1 | 20/2 | 40/4 | 64/6 | 96/9 | 128/12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Galerkin impedance error | 0.58% | 4.36% | 9.23% | 12.09% | 14.21% | 15.59% |

The drift already appears on the first two meshes, whose shortest segments exceed 11 radii. At 128/12 the answer is 0.367768 + j10.749851 Ω. The sphere power differs from input work by about 0.0007%. An accurate power integral can coexist with a large impedance error.

## Stepped tubing and reciprocity

The [W4RNL examples](../../../compatibility/validation/README.md) have two taper profiles. On the high-step element the center tube diameter changes from 3.419 to 0.875 inches at the joint. [The additional tests](taper.py) use perfect conductors, free space and 14.175 MHz. They compare the ordinary and extended kernels on the same metal and repeat `EK` after setting every radius to the tip radius.

| High step | Feed span, mm | Radiation / input | Transfer discrepancy |
| --- | ---: | ---: | ---: |
| Ordinary kernel, 51 segments | 203.2 | 1.000003 | < 10⁻¹⁰% |
| `EK`, uniform radius, 51 segments | 203.2 | 1.000001 | < 10⁻¹⁰% |
| `EK`, 51 segments | 203.2 | 2.144616 | 84.77% |
| `EK`, 153 segments, one driven segment | 67.73 | 1.340611 | 48.39% |
| `EK`, 153 segments, original drive | 203.2 | 2.328191 | 95.97% |

The [two-port check](evidence/taper.csv) applies one volt first at the center and then on the original interval just past the first right-hand step. It uses the same weights for the receiving current. Reciprocity requires Y₁₂ = Y₂₁. The table gives |Y₁₂ − Y₂₁| divided by |(Y₁₂ + Y₂₁)/2|. On the coarse `EK` model these admittances are 10.640 − j2.853 and 26.306 − j7.006 mS. [A second check](../../../tests/test_galerkin_validation.py) recovers them through the public interface with in-phase and opposing voltage drives.

For the original center-driven coefficients i, split the real work ½ Re(iᴴ Z i) between (Z + Zᵀ)/2 and (Z − Zᵀ)/2. Use the ordinary transpose for reciprocity. Keep the solved currents unchanged. In units of input power the two contributions are **+2.144602 and −1.144602**. The first nearly matches the 2.144616 radiated. The second accounts for nearly all the imbalance. The low-step `EK` example shows a smaller effect, 1.020967 radiated and a 3.50% transfer discrepancy at the original resolution.

Doubling the analytical integration order and separately projecting the historical point field with tighter source integration reproduce the problem. On both original `EK` meshes the independent projection differs by less than 5 × 10⁻¹¹ in relative matrix norm. This localizes a defect in reciprocity under the extended radius treatment. It does not establish a correct physical joint model or justify symmetrizing the matrix by itself.

### One step away from the source

[This ten-line deck](step.nec) reproduces the issue on a straight 0.5 m dipole at 300 MHz. The radius drops from 2 mm to 1 mm three intervals past the drive. The shortest segment is 11.9 radii long. No feed touches the junction. The [parameter sweep](step.py) uses the central drive and a second port on original interval 16. It holds both widths constant during refinement.

| `EK` on 21 segments | Radiation / input | Transfer discrepancy |
| --- | ---: | ---: |
| Step after 19, near the tip | 1.003580 | 0.12% |
| Step after 14, away from the drive | 1.039566 | 17.31% |
| Step after 11, at the edge of the drive | 1.136885 | 21.43% |

With 63 pieces and the step after 14, the ratio is 1.040258 and the transfer discrepancy is 18.01%. Even a 1.25 to 1 mm step there gives a 5.22% transfer discrepancy on the original mesh. In the [36 calculations](evidence/step.csv) every ordinary-kernel and uniform-radius control has a transfer discrepancy below 10⁻¹⁰% and a power imbalance below 0.004%. This failure can occur on ordinary cuts with a single change in diameter.

### The potential at the step

The [work and transfer decomposition](evidence/step-terms.csv) holds both `EK` solutions fixed. Let Z x₁ = b₁ and Z x₂ = b₂ for the two unit drives. Each real drive vector b also measures its port current by bᵀ x. A matrix contribution M therefore supplies

```text
ΔY(M) = x₁ᵀ M x₂ − x₂ᵀ M x₁
Σ ΔY(M) = Y₂₁ − Y₁₂ .
```

Separate the unaveraged reduced interaction from the extra extended-kernel terms, retaining the `EK` field normalization. At the interior junction, the signed end currents multiply charge potentials evaluated at **different** receiver radii. To isolate that contribution, take the difference from evaluating both at the [common radius](../radii.md#one-scalar-potential-at-a-joint). Retain each computed end current in this subtraction, including small continuity residuals. The remaining unaveraged reduced interaction yields the ordinary solver's matrix on reciprocal averaging and restoring its field normalization.

For the 2 to 1 mm step after interval 14 on 21 segments, the signed contributions are

| Contribution | Y₂₁ − Y₁₂, mS | Skew work / input |
| --- | ---: | ---: |
| Two potentials at the junction | +1.130289 − j0.711839 | −0.0399670 |
| Remaining reduced term | +0.000045 + j0.000024 | +0.0000073 |
| Extended source and radius terms | +0.003172 − j0.002458 | +0.0004416 |
| Total | +1.133506 − j0.714273 | −0.0395182 |

The sum of the last two contributions has magnitude **0.30%** of the transfer discrepancy here and **1.21%** at 63 segments. With the step beside the drive it reaches **5.90%** at 63 segments. Contributions partly cancel near the tip. This identifies a first target for a reciprocal junction formulation. The numbers describe the original currents and cannot predict a corrected impedance.

## Monopole on a conducting box

The [16 approximate measured admittances](../../../compatibility/validation/evidence/box.csv) come from figures 3.1.3 and 3.1.4 in section 3.1 of the [supplied 2019 NEC-5 Validation Manual](../../../compatibility/validation/README.md). The [fixture](cube.py) puts a 60 mm vertical monopole of radius 0.8 mm on a 100 mm cube. The 1 V drive spans the lowest 7.5 mm for the main comparison. Use the top center or displace the wire 51.5 mm along the diagonal. The simulation assumes infinite perfect ground. The reported measurement used a 780 mm square plane. The feed hardware and transcription uncertainty remain unresolved. The comparison cannot establish a quantitative acceptance tolerance.

At the center at 1140 MHz the approximate measurement is 44.5 + j0 mS. Here are three [Galerkin predictions](evidence/cube.csv). All four sides have 11 × 11 cells. The square under the wire splits into four children in every case.

| Top | Wire segments | G + jB, mS | Downward zero of B, center | Near a corner |
| --- | ---: | ---: | ---: | ---: |
| 11 × 11 | 8 | 6.667 + j16.676 | 1306 MHz | 1337 MHz |
| 11 × 11 | 16 | 6.793 + j16.745 | 1304 MHz | 1336 MHz |
| 21 × 21 | 16 | 3.023 + j11.450 | No bracket | No bracket |

The last two columns interpolate between samples. The measured crossings are near 1140 MHz and between 1180 and 1200 MHz. At either position the finer top gives no downward crossing between sampled points from 1060 to 1340 MHz. At the center, going from eight to sixteen wire segments moved impedance by 0.43–1.56% on the coarser top and 1.03–1.60% on the finer top. Changing only the top at sixteen segments moved it by **29.01–50.83%**. The table of raw values also includes NEC-2 and the separate 3.75 mm drive. Two spot checks of the NEC-2 admittance against the native NEC2DX printed currents agreed to printed precision.

**Check energy without the measurement.** Integrate |rE|² / (2η) in both polarizations over the upper hemisphere for the perfectly conducting geometry. [The calculation](cube_power.py) uses the unrounded complex `RP` values and the voltage work at the same feed. It combines periodic azimuthal averaging with Simpson integration in polar angle, including the sine weight. The finest grid has 73 polar and 144 azimuthal directions.

| Structure | NEC-2 radiation / input | Galerkin radiation / input |
| --- | ---: | ---: |
| Bare wire on the plane, six cases | 0.998802–0.999822 | 1.000075–1.000083 |
| Wire on the box, twelve cases | 0.96586–1.01828 | 1.01527–1.05254 |

The [power checks](evidence/cube-power.csv) include both wire segment counts at 1140 MHz at the center and at 1180 and 1200 MHz near the corner. The last angular refinement changed each ratio by less than 0.000002. Even with uncertainty about the physical fixture, the simulated passive PEC structure must balance power. The two methods share the magnetic surface equations. See the [contact integral](../surfaces.md) for the different electric tests.

## The manual probes

[235 Galerkin measurements](evidence/manual.csv) use the same input bytes as the earlier [Fortran study](../../../compatibility/validation/README.md). [Extra columns](evidence/manual-controls.csv) contain 33 translated loops and the input work and losses for the radiation tests. The [original scorer](../../../compatibility/validation/score.py) requires every row and measurement. Successfully processing the results says the observations are complete.

* **42 feed tests.** For lossless dipoles, the largest absolute discrepancy between integrated radiation and accepted power as a fraction of input was 1.88 × 10⁻¹⁰ or less, compared with 0.233 in the printed Fortran study. This checks energy across unequal cuts.
* **144 open-line jobs.** Two 10 m wires of diameter 2 mm are driven at ±1 V in the middle. At 299.8 MHz use the input susceptance slope over ±250 ppm to estimate the characteristic impedance. At 401 intervals per wire the change from ±500 ppm was below 0.0063% and the change from 201 intervals below 0.82% for Galerkin. The largest common to differential current ratio was below 5.4 × 10⁻¹³. Yet at 1.1 diameters the result is nearly twice the ideal TEM impedance. Check finite length, the effective port and circumferential current before attributing an error to one cause.
* **16 stepped dipoles.** With the ordinary kernel, radiation plus conductor loss agreed with input within 3.1 × 10⁻⁶ of the input, including the 25 MS/m cases. With `EK` the [reciprocity test](#stepped-tubing-and-reciprocity) explains the largest discrepancy.
* **33 small loops.** Five negative resistances and three noninductive reactances occurred at perimeters of 0.0002 wavelength or less. Some negative resistances are very small. The 88-piece loop at 0.0001 wavelength has a more conspicuous failure. A rigid translation of 1 m changed X from +0.0378 to −0.2103 Ω. In the [loop screen](../../../compatibility/validation/log.md#small-driven-and-parasitic-loops) all three original meshes met the scaling, resistance and current criteria at the sampled perimeters from 0.02 through 0.001 wavelength. At 0.0005 wavelength, resistance errors against the small-loop limit were +0.57%, −23% and +317% on 22, 44 and 88 pieces. Resolving finer cuts alone offers no guarantee. The translated controls record terminal quantities only.

| Center spacing / diameter | Ideal TEM, Ω | Fortran, Ω | Galerkin, Ω | Galerkin with `EK`, Ω |
| ---: | ---: | ---: | ---: | ---: |
| 1.1 | 53.23 | 106.03 | 106.16 | 106.17 |
| 2 | 158.03 | 170.21 | 170.41 | 170.42 |
| 5 | 275.09 | 277.09 | 277.42 | 277.43 |
| 10 | 359.19 | 359.39 | 359.91 | 359.93 |

## Reproduce

Use the research checkout with PyTorch and NumPy 2. Run from its root. The first two commands after setup check the stored measurements and a few live controls. The remaining commands regenerate the tables. The native executable and the local PDF are unnecessary for these calculations.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest tests.test_galerkin_validation tests.test_galerkin_flux
python -m compatibility.validation.score experiments/solvers/validation/evidence/manual.csv
python -m experiments.solvers.validation.straight > "$out/straight.csv"
python -m experiments.solvers.validation.passive --jobs 3 > "$out/passive.csv"
python -m experiments.solvers.validation.passive --boxes --jobs 4 > "$out/boxes.csv"
python -m experiments.solvers.validation.rectangles "$out/passive.csv" --jobs 4 > "$out/rectangles.csv"
python -m experiments.solvers.validation.asymmetric --jobs 4 > "$out/asymmetric.csv"
python -m experiments.solvers.validation.taper --jobs 4 > "$out/taper.csv"
python -m experiments.solvers.validation.step > "$out/step.csv"
python -m experiments.solvers.validation.step --terms > "$out/step-terms.csv"
python -m experiments.solvers.validation.cube --jobs 3 > "$out/cube.csv"
python -m experiments.solvers.validation.cube_power --jobs 3 > "$out/cube-power.csv"
python -m experiments.solvers.validation.manual "$out/probes" --jobs 5
python -m compatibility.validation.score "$out/probes/manual.csv"
```

The manual sweep verifies both sets of deck hashes before solving. For an interrupted sweep, repeat the `manual` command with the same output path and `--resume`. It requires matching source and interpreter identities. Completed tables live inside `probes`. All other commands write CSV to standard output. The [tests](../../../tests/test_galerkin_validation.py) check geometry, signs, units, drive support, the two-port experiment and consistency with earlier tables.
