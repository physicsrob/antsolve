# EX 5 charge-discontinuity source

[The kernel](../antsolve/kernels/discontinuity.py) covers one EX 5 source on an interior segment of a single, uniformly segmented, straight GW wire in free space. It supports the ordinary thin-wire kernel and optional LD 5 conductivity loading. It assumes no networks or patches. Geometry and current evaluation use float64 and complex128 PyTorch tensors at one frequency.

## Source and port

Call `solve(plan, g, basis, factors)` with a normal wire plan containing the source voltage, its geometry, `plan.basis(g)` and the LU factors of the ordinary wire matrix. The result contains the three corrected current coefficient arrays in amperes and a one-element tensor for the current at the source. The kernel leaves the structure, ordinary basis and factorization unchanged.

1. QDSRC temporarily disconnects the first end of the requested segment and calls TBF with end capacitance disabled. For this geometry only two segments contribute, the fed segment and its next neighbour. The radius-dependent TBF factors cancel for equal radii. The kernel builds this temporary basis directly.
2. The historical factor −0.01666666667j relates the voltage to the temporary current through the logarithm of segment length over radius and the current derivative at the first end. The negative field of this temporary current drives the ordinary solve. Calling `Plan.assemble` with a single extra column includes the local LD 5 term. This reuses the existing tiled field evaluation, which still evaluates interactions for all source segments.
3. CABC adds the temporary current back to the solved expansion on those same two segments. `excitation(plan, g)` exposes both the right-hand side and this additive correction for diagnostics.
4. NETWK evaluates the starred input port at the first endpoint. For normalized segment length L and coefficients in amperes the port current is A − B sin(πL) + C cos(πL). The ordinary segment current table uses A + C at the center. The port current determines input impedance and accepted power.

## Validation

The [offline tests](../tests/test_discontinuity_kernel.py) include the four solutions of [manual job 2](../compatibility/lineage/printed/guide01-04.nec), a loaded-source correction, complex voltages, factor reuse and a length-gradient check. The wire in job 2 is 0.5 m long with eight segments. The source sits at the start of segment 5.

| MHz | Conductivity in S/m | Input impedance in Ω |
| ---: | ---: | ---: |
| 200 | Perfect conductor | 26.57617 − j632.06043 |
| 250 | Perfect conductor | 47.14309 − j272.37195 |
| 300 | Perfect conductor | 80.55105 + j45.71443 |
| 300 | 3.72 × 10⁷ | 112.42970 + j65.42758 |

The [native diagnostic](../tests/test_discontinuity_kernel_trace.py) extracts only job 2 from the authenticated guide, checks the extracted bytes, and adds four fixed controls on a seven-segment inclined wire. These exercise off-center complex voltages in both wire orientations, LD 5 on just the adjacent segment and electrically short segments. Each control runs in isolated directories with each original binary and a temporary instrumented build. The additional writes capture the drive, solution, CABC coefficients before and after correction, port current, impedance and accepted power. The timing-independent listings must stay unchanged.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_discontinuity_kernel
# With both pinned builds and the recovered study in .build
ANTSOLVE_NATIVE=.build .venv/bin/python -m unittest tests.test_discontinuity_kernel_trace
.venv/bin/python -m tests.test_discontinuity_kernel_trace .build > .build/discontinuity.tsv
```

All 16 starred input rows agreed exactly at printed precision. The table gives the largest relative errors across both builds. Array comparisons use the relative 2-norm.

| Quantity | Guide job 2 | All controls |
| --- | ---: | ---: |
| Excitation | 1.32 × 10⁻¹⁵ | 9.42 × 10⁻¹⁴ |
| CABC additive correction | 4.91 × 10⁻¹⁶ | 4.91 × 10⁻¹⁶ |
| Corrected A, B and C | 4.61 × 10⁻¹⁴ | 1.32 × 10⁻¹⁰ |
| Center currents | 2.33 × 10⁻¹⁴ | 1.78 × 10⁻¹¹ |
| Endpoint current | 2.39 × 10⁻¹⁴ | 1.64 × 10⁻¹² |
| Input impedance | 2.39 × 10⁻¹⁴ | 1.64 × 10⁻¹² |
| Accepted power | 2.35 × 10⁻¹⁴ | 4.77 × 10⁻⁸ |

The 20 MHz control has a strongly reactive feed and accepts only 3.09 × 10⁻¹⁰ W. The test permits a relative difference of 10⁻⁶ for that power and 10⁻⁹ for all other comparisons.
