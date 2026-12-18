# Six Yagis measured at 400 MHz

**Both solvers predict less forward gain than NBS measured on all six arrays.** The mean absolute difference is 0.266 dB for NEC-2 and 0.270 dB for Galerkin. The largest difference between their predictions is 0.0185 dB. NBS estimated gain repeatability of 0.2 dB and accuracy of 0.5 dB. This experiment cannot distinguish the methods on forward gain.

The three-element pattern shows a larger discrepancy. Both methods predict an H-plane beam about 16° wider than measured and a front-to-back ratio about 6 dB higher. Agreement on forward gain alone would miss both effects.

## Forward gain relative to the folded dipole

Peter P. Viezbicke's [*Yagi Antenna Design*, NBS Technical Note 688 (1976)](https://doi.org/10.6028/NBS.TN.688) describes the range in §2 and gives measured gains in Table 1 on printed page 7. The 2.2λ row uses the table value of 12.25 dB. Each residual below is simulation minus measurement. All gain columns use dB.

| Boom (λ) | Elements | NBS | NEC-2 | Residual | Galerkin | Residual |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.4 | 3 | 7.10 | 6.767 | −0.333 | 6.785 | −0.315 |
| 0.8 | 5 | 9.20 | 8.969 | −0.231 | 8.969 | −0.231 |
| 1.2 | 6 | 10.20 | 10.169 | −0.031 | 10.167 | −0.033 |
| 2.2 | 12 | 12.25 | 11.956 | −0.294 | 11.948 | −0.302 |
| 3.2 | 17 | 13.40 | 13.073 | −0.327 | 13.058 | −0.342 |
| 4.2 | 15 | 14.20 | 13.817 | −0.383 | 13.805 | −0.395 |

NBS compared each matched Yagi with a matched folded dipole at the same height. By reciprocity we use the transmitting pattern. Each method solves the [isolated folded dipole](../../benchmarks/nbs/free/reference.nec) once and each [nominal Yagi](../../benchmarks/nbs/free/) once. From each original `RP 0` grid we take the unrounded total power gain along +x (θ = 90°, φ = 0°), normalized to accepted power. We subtract that method's folded-dipole gain in dBi from each Yagi's gain in dBi. The references are 2.221845 dBi for NEC-2 and 2.220341 dBi for Galerkin. This subtraction defines `relative_dBd` in the [results CSV](evidence/nbs.csv). The matched comparison needs no 50 Ω mismatch correction.

## Two short arrays

Section 3.6 supplies these pattern measurements. The experimental estimates for gain above give no error bounds for beamwidth.

| Elements | Quantity | NBS | NEC-2 | Galerkin |
| ---: | --- | ---: | ---: | ---: |
| 3 | E-plane width | 57° | 58.64° | 58.52° |
| 3 | H-plane width | 72° | 88.07° | 87.75° |
| 3 | Front to back | 8 dB | 14.47 dB | 14.31 dB |
| 5 | E-plane width | 48° | 46.96° | 46.77° |
| 5 | H-plane width | 56° | 57.21° | 56.89° |
| 5 | Front to back | 15 dB | 12.84 dB | 12.45 dB |

Two additional `RP` requests reuse the solved currents. The E-plane cut varies φ from −90° to +90° at θ = 90°. The H-plane cut varies θ from 0° to 180° at φ = 0°. We sample every 0.25° and interpolate in dB between neighboring points at the first crossing 3 dB below forward gain on each side. The width is the angle between those crossings. Front to back subtracts the original grid's gain along −x (θ = 90°, φ = 180°) from its gain along +x.

## Limits of the reconstruction

The range used low-angle illumination 3λ above ground. The nominal decks assume horizontal incidence in free space, lossless conductors and no support boom or matching hardware. Each folded driver has two 0.5λ arms 0.025λ apart. Each arm and each parasitic element has 21 segments. Both methods keep these segments. The feed construction, site and precise illumination angle are uncertain. No parameters were fitted.

The [earlier reconstruction study](../../benchmarks/nbs/README.md#reconstruction-and-sensitivity) illustrates the scale of that uncertainty. In its example soil model, changing the elevation from 1° to 8° changed the largest absolute gain discrepancy from 0.37 to 1.22 dB. That earlier PyNEC sweep remains separate. The present comparison reads only nominal case labels, segment counts and measured NBS values from [the source table](../../benchmarks/nbs/nbs.csv). The shared residuals cannot identify a specific solver error or a missing part of the model.

## Reproduce

From the checkout root with the package dependencies available, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m compatibility.validation.nbs --check
python -m unittest tests.test_nbs_solvers
python -m compatibility.validation.nbs > nbs-new.csv
```

To check a wheel installed in a virtual environment, use that environment's Python with the [script](nbs.py) and the same thread settings. The script locates the decks and recorded data relative to its own path.

```sh
python -I /path/to/checkout/compatibility/validation/nbs.py --check
```

The CSV retains six decimal places for reproducibility. `--check` compares computed values to the recorded calculations with an absolute tolerance of 0.0001 dB or 0.0001°. Those tolerances detect numerical changes. The measured discrepancies remain visible regardless of whether replay passes.
