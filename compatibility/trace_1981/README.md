# Can PyTorch solve the recovered 1981 systems?

**Yes for these 14 fixed-column wire inputs.** Giving PyTorch the exact matrix and drive from the [1981 reconstruction](../printed/README.md) yields expansion coefficients within 2.06 × 10⁻¹³ in relative norm on every input. Assembling the system independently in PyTorch raises the largest discrepancy to 0.00828. Keep the ordinary complex128 Torch solve for this work. Prioritize electrical scaling, assembly and field projection when specifying compatibility.

These are a subset of the [direct comparison](../printed_candidate/README.md). They use 617 segments, 38,029 complex matrix entries and both polarizations in 38,008 directions. Each pair received identical fixed bytes. We made no frequency shifts, soil edits or changes to either solver. All fourteen report pairs have numerical differences.

| Input | Matrix difference | Coefficients with native system | Coefficients with independent system | Absolute unrounded feed difference |
| --- | ---: | ---: | ---: | ---: |
| Half-wave dipole | 2.51 × 10⁻⁷ | 9.22 × 10⁻¹⁵ | 0.000154 | 14.44 mΩ |
| Parallel wires | 2.66 × 10⁻⁷ | 2.06 × 10⁻¹³ | 0.00173 | 12.54 mΩ |
| Horizontal dipole over simple soil | 5.11 × 10⁻⁸ | 1.32 × 10⁻¹³ | 0.000542 | 23.78 mΩ |
| FUNET Yagi, disk solve | 1.92 × 10⁻⁶ | 6.98 × 10⁻¹⁴ | 0.00828 | 192.79 mΩ |

The [stage measurements](stages.tsv) and [controls](controls.tsv) use the [earlier definitions](../intermediates/README.md#capture-and-alignment), with the reconstructed NEC as reference. Reported errors use full native norms. Replacing the matrix explains the coefficient discrepancy to the precision shown. Replacing the drive afterward contributes at most 9.60 × 10⁻¹⁶. Both native and Torch normwise backward errors stay below 4 × 10⁻¹⁶. These observations on one host do not set a production tolerance.

## Check the earlier NEC2DX diagnosis directly

The twelve models common to both experiments have identical numeric records in their free and fixed versions. The [run index](runs.tsv) compares stored hashes from the [original NEC2DX runs](../intermediates/runs.tsv) against the fixed-input results. Torch array archives match on all twelve. The native trace files on units 88–99 also match byte for byte on all eleven smaller jobs. The FUNET Yagi uses disk storage in the historical build. Increasing only its matrix capacity gives the twelfth matching native trace. The reflector and Moxon below are additional fixed controls with no prior NEC2DX trace in that comparison. A dash marks those missing comparisons.

- The Torch wavelength is 14.5507 ppm shorter. All 42,611 recorded direct and image paths agree with the KH and EK selection predicted from Torch geometry. They split into 35,402 thin-wire, 441 extended and 6,768 lumped contributions. The closest native approach to KH is 0.00002466 wavelengths on the reflector. These inputs do not test equality at the threshold.
- Projecting the native current functions on the native geometry and angles gives a relative field difference near 11.44 ppm on all 13 free-space or perfect-ground examples. The historical field multiplier uses 2 × 3.141592654 × 29.97922085, from FFLD in the hosted listing. Applying its ratio to the Torch multiplier only in the comparison leaves at most 2.27 × 10⁻⁹ on those 13 examples. The simple-soil case retains 1.60 × 10⁻⁶. The [separate ground controls](../intermediates/README.md#what-the-controls-establish) investigate this term.
- These fields precede the range-dependent phase. On the 10 km Yagi, the candidate's full pre-range field difference is 0.00767. The propagated [printed difference](../printed_candidate/results.tsv) is 0.666.

## Solve precision

The [CPU experiment](precision.py) reuses the 14 native matrices and drive vectors. It changes only the linear solve. Each result uses the same double-precision historical basis to recover feed current and impedance. The [measurements](precision.tsv) compare complex impedance with the unrounded native value. A printed match requires both components to round to the same six significant digits.

| PyTorch solve | Worst relative impedance error | Printed matches |
| --- | ---: | ---: |
| Double | 2.01 × 10⁻¹³ | 14/14 |
| Single | 1.02 × 10⁻⁴ | 4/14 |
| Single with one refinement step | 1.05 × 10⁻⁸ | 14/14 |

The mixed path computes the residual in complex128, reuses the complex64 LU factors to solve for a correction and adds it in complex128. This retains the original matrix. The experiment measures neither peak memory nor speed, single-precision assembly or GPU behavior. Printed matches are a diagnostic only. The [earlier 64-case study](../../research/performance.md#precision-and-scale) also tested a second correction.

After running the trace command below, rerun this check from the repository root. The comparison uses the pinned host and single-threaded libraries. Other devices or libraries can change the final digits.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  .venv/bin/python -m compatibility.trace_1981.precision .build/trace-1981 > .build/precision.tsv
diff -u compatibility/trace_1981/precision.tsv .build/precision.tsv
```

## Why matrix capacity matters

In [three storage controls](capacity.tsv) the recovered program assembled exactly the same matrix M and drive at its published 4,000-complex capacity and at 90,000. The geometry, bare interactions and both basis maps also agree. **The two paths factor different orientations of M.** Each solves the original equation. Different rounding during the solves can move very weak polarization components across a reporting threshold.

| Input | Disk blocks × width, last used | Row swaps, disk / memory | Relative coefficient change | Unequal decoded fields |
| --- | --- | ---: | ---: | ---: |
| Reflector | 4 × 22, 22 | 38 / 45 | 5.04 × 10⁻¹⁵ | 1,090 second gains, including 1,014 floor changes |
| FUNET Yagi | 6 × 19, 10 | 32 / 32 | 1.46 × 10⁻¹³ | 0 |
| Delaware Moxon | 3 × 28, 14 | 15 / 22 | 5.30 × 10⁻¹⁵ | 2 first gains and 6 theta phases |

Across the three controls all 6,626 total gains agree. The largest changed component gain is −150.76 dBi. The largest absolute feed difference is 1.28 × 10⁻¹¹ Ω or less. Keep storage diagnostics, component values and floor transitions separately observable. A whole-report mismatch can coexist with essentially equal total fields.

The [factor checks](storage.tsv) reconstruct L, U and the permutation P. In memory FACTR gives LU = PM. On disk LFACTR gives LU = PMᵀ, and LTSOLV handles the transposed solve and final permutation. The relative residual in the expected orientation stays below 4.24 × 10⁻¹⁶. Using the opposite orientation gives 0.093 to 0.197 on these three models. This is a transpose without conjugation.

## Trace and reproduction

The [instrumentation](capture.py) inserts WRITE statements at 17 locations in private copies of the two pinned sources. It checks the source hashes, compiler, flags and COMMON sizes. The [diagnostic manifest](build.json) records the result. Each of the 17 instrumented runs preserved its normal listing after removing timing and all twelve native matrix files matched their controls byte for byte. [Alignment checks](alignment.py) verify the actual observer and source order, repeated TRIO records and partial final block.

| Files | Recorded evidence |
| --- | --- |
| Units 84–85 | Pivot history plus the in-memory factors or final disk permutation |
| Units 86–87 | CMSET block spans and EFLD branch, direct or image index, segment offset and electrical distance |
| Units 88–99 | The [shared trace schema](../intermediates/README.md#capture-and-alignment). For disk traces keep one verified copy of TRIO and reorder only the bare interactions into source then observer order. CMSET writes active entries in consecutive observer rows. |
| Units 11–14 | Native blocked matrix, packed factors, reordered factors and reverse block sequence. Compare active entries of unit 11 to the pre-factorization trace and verify both permutations and the reverse sequence. |

Use the recorded [compiler profile](../fortran/README.md), recovered build, NumPy and CPU PyTorch. The replay takes about 62 MiB in a fresh directory. It compares all five tables and the diagnostic manifest against this host's results. It needs no NEC2DX trace directory or network. The tests use the saved evidence and synthetic controls and run without Fortran.

```sh
.venv/bin/python -m unittest tests.test_trace_1981
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  .venv/bin/python -m compatibility.trace_1981.replay \
  --build .build/reference --printed .build/printed \
  --output .build/trace-1981 --check
```

Each case retains the Torch input, report and arrays. Each native variant has separate control and trace folders. The two unit hashes in the run index cover sorted LF-terminated lines of filename, one space and SHA-256. The raw hash covers all Fortran unit files. The aligned hash covers shared units 88–99 only. This experiment covers one voltage source, one frequency and one pattern per unsymmetrized wire job. The conclusions require separate checks for other source types, networks, symmetry, surfaces and other ground modes.
