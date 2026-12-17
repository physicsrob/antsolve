# Where the wire solutions diverge

**Keep the ordinary Torch linear solve for the next compatibility experiment. Investigate electrical geometry and assembly first.** On twelve identical public decks the relative difference in expansion coefficients reached 0.00828. When Torch solved the exact matrix and right-hand side captured from NEC2DX, the largest difference from the native solution was 2.06 × 10⁻¹³. Neither solver's scaled residual exceeded 3.16 × 10⁻¹⁶ on the original inputs.

The [measurements](stages.tsv) span 459 wire segments, 25,385 complex matrix entries and both polarizations in 33,645 directions. These are twelve single-source, single-frequency inputs from the paired study, each with one pattern. All twelve have a measurable unrounded impedance difference. Sixteen **altered input pairs** isolate causes. Only `original` rows describe same-input comparisons. The work changes no solver constants, physical approximations or candidate output.

| Original input | Relative matrix error | Relative coefficient error | Absolute port difference | Port difference at matched wavelength |
| --- | ---: | ---: | ---: | ---: |
| [Half-wave dipole](../../benchmarks/models/half.nec) | 2.51 × 10⁻⁷ | 0.000154 | 14.44 mΩ | 0.139 µΩ |
| [Parallel wires](../../benchmarks/models/parallel_lines.nec) | 2.66 × 10⁻⁷ | 0.00173 | 12.54 mΩ | 0.113 µΩ |
| [Horizontal dipole over perfect ground](../../benchmarks/models/horizontal_g1.nec) | 5.12 × 10⁻⁸ | 0.00106 | 24.1 mΩ | 0.214 µΩ |
| [Horizontal dipole over finite ground](../../benchmarks/models/horizontal_g0.nec) | 5.11 × 10⁻⁸ | 0.000542 | 23.8 mΩ | 92.8 µΩ |
| [FUNET Yagi](../models/free/funet-yagi.nec) | 1.92 × 10⁻⁶ | 0.00828 | 193 mΩ | 2,525 µΩ |

## What the controls establish

1. **Operator and solution.** Start from the native expansion coefficients. Solve the captured system in Torch, then substitute the Torch matrix, then the Torch drive vector. The [three differences](controls.tsv) are `x_solve_rel`, `x_matrix_rel` and `x_rhs_rel`, each normalized by the native coefficient norm. On the original inputs, replacing the matrix accounts for the coefficient discrepancy to the precision shown. The drive substitution contributes at most 9.60 × 10⁻¹⁶. The parallel-wire system has a spectral condition number of about 12,500. Small matrix errors can matter at the port.
2. **Wavelength.** The same frequency gives a Torch wavelength 14.5507 ppm shorter. In `same_lambda` change only the native FR token by the [previously specified ratio](../frequency/README.md). Every port difference shrinks. The half-wave dipole moves from 0.014443 Ω to 0.000000139 Ω. The earlier apparent match at printed precision still contains a small discrepancy. The short dipole also illustrates why coefficient agreement alone is insufficient. Its original coefficient difference is 8.69 × 10⁻⁷ while the basis contribution to the center-current difference is 2.91 × 10⁻⁵.
3. **Loss in simple finite ground.** At matched wavelength, NEC2DX line 625 uses 59.96 × conductivity × wavelength for the negative imaginary part of relative permittivity. [Torch](../../experiments/tensor/wire.py) uses η/(2π) ≈ 59.95912754. In `same_soil` multiply the native GN conductivity by (η/(2π))/59.96. The measured relative difference in the loss term falls from 1.46 × 10⁻⁵ to 1.11 × 10⁻¹⁵. The port difference drops from 92.8 to 0.214 µΩ. The reciprocal control `reverse_soil` yields 185 µΩ. Combined errors can cancel. The unadjusted far field actually moves closer in the reverse trial.
4. **Widely separated wires.** On the Yagi, both programs place the same [6,512 of 11,025 ordered pairs](cutoff.tsv) on the lumped-element side of the KH cutoff. At matched wavelength the three bare interactions differ by 2.46 × 10⁻¹¹ inside and 1.14 × 10⁻⁵ outside. NEC2DX lines 2831 and 2855–2876 use 376.73 where Torch uses η ≈ 376.73430918. Comparing the outer Torch terms times 376.73/η with the native terms leaves 1.52 × 10⁻⁹ relative error. This diagnostic ratio never enters a solve. In `kh10` insert `KH 0 0 0 0 10.` before EX in **both** matched-wavelength decks to move every Yagi pair inside the cutoff. The port difference drops to 1.75 µΩ. The same KH experiment on the [FUNET monopole](../models/free/funet-monopole.nec) reduces 651 µΩ to 3.34 µΩ.
5. **Far-field projection.** Feed the captured geometry, current functions and radian angles to the existing Torch field projector. On all eleven original free-space or perfect-ground examples the remaining relative field discrepancy is about 11.44 ppm. The native wire multiplier has magnitude 2 × 3.141592654 × 29.97922085 (lines 3979–3980, 4034–4057 and 4126–4127). The Torch multiplier has magnitude η/2. Comparing the projected fields after multiplying by the ratio of those constants leaves at most 2.27 × 10⁻⁹ relative error. No fitting, phase rotation, component dropping or null mask is involved. Over finite ground, the corresponding error at matched wavelength is 1.60 × 10⁻⁶ and falls to 8.94 × 10⁻¹¹ with the independent GN control.

These tests give reasons to keep wavelength, ground loss, the KH approximation and radiation multipliers separately identifiable in each compatibility profile. The constant ratios were read from source. They are diagnostic predictions. No production tolerance or general solution for patches, networks, other ground options or ill-conditioned systems follows. Even after the controls, small numerical differences remain.

## Capture and alignment

[Instrumentation](capture.py) inserts only WRITE statements into a private copy of the [pinned, host-adapted NEC2DX source](../fortran/build.json). Line numbers here refer to `sources/dx/nec2dx.f` from that build. The [diagnostic manifest](build.json) records the compiler, unchanged flags, insertion sites and binary hash. Each real component is recorded with eighteen significant decimal digits. All 28 instrumented reports reproduce the ordinary native listings after removing timing. The candidate uses the CPU [Plan](../../experiments/tensor/wire.py) in float64 and complex128, with the legacy quadrature and 64-row tiles. Every solved center current is checked against the [batch backend](../backend.py). Its RP values supply the ordinary Torch field comparison.

[The alignment checks](stages.py) keep segment order, tags, driven segment and angle pairs explicit. Let λ be wavelength in metres and s be segment length in wavelengths.

| Trace files | Meaning and checks |
| --- | --- |
| `fort.88`, `fort.95` | Sizes, frequency in MHz, λ, KH, tags, centers and radii in wavelengths, direction cosines, lengths and unscaled current functions |
| `fort.89`, `fort.94` | Sparse TRIO fill and TBF output bases. Sum repeated contributions into separate arrays indexed by function, physical segment and expansion column. These maps agree exactly on every native run here. |
| `fort.90`, `fort.98`, `fort.99` | Bare constant, sine and cosine responses, including images when present. Separately capture loading in Ω per normalized length and complex relative permittivity where requested. |
| `fort.91`, `fort.92`, `fort.93` | Matrix M before FACTR, drive b in V/m, and solution x in A/m before CABC. Native storage is transposed. Reading its linear buffer in C order restores rows of observers and columns of unknowns. The nonzero drive is −V/(sλ). |
| `fort.96`, `fort.97` | Source tag, absolute segment, voltage, current, impedance and the ordered complex radiation components before range propagation. Multiply both native field components by λ for rE in volts. |

Rebuild M as the sum of three kernel–basis products, subtracting the load times the local constant-plus-cosine basis. Recover physical A, B and C by applying the output basis to x and multiplying by λ. Center current is A + C in amperes. Port impedance is voltage divided by center current. The largest internal reconstruction or consistency error across both implementations and all trials is below 1.18 × 10⁻¹³. This checks trace interpretation separately from cross-implementation accuracy.

All relative errors use the full native array norm, Euclidean for vectors and Frobenius for matrices or stacks. Backward error is ‖Mx − b‖₂/(‖M‖₂‖x‖₂ + ‖b‖₂). The current controls substitute wavelength, then the center-current basis, then x. Their three relative contributions are the absolute `lambda_ppm` divided by one million, `I_basis_rel` and `I_x_rel`. Norms of separate differences need not add. `rE_common_rel` holds native inputs to projection fixed and `rE_scaled_rel` adds the analytical multiplier ratio. Both use the pre-range field. The [earlier printed comparison](../frequency/README.md) includes propagation to 10 km for the FUNET Yagi. A blank cell means the corresponding load, ground or distance group is absent.

## Reproduction

Use the recorded [GNU Fortran profile](../fortran/README.md) and the Torch environment. The script recompiles into a fresh directory, runs the original and traced executables in isolated subdirectories and checks the four tables and build manifest byte for byte on the recorded host.

```sh
.venv/bin/python -m unittest tests.test_intermediates
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  .venv/bin/python -m compatibility.intermediates.replay \
  --build .build/reference --output .build/intermediates --check
```

The [run index](runs.tsv) records both input and timing-independent listing hashes. Each original pair links back to the [study](../evidence/study/comparison.csv) or [public cases](../evidence/public/comparison.csv) by these hashes. The raw run directory retains the Torch arrays in `torch.npz` and native arrays in `trace/fort.*`. The native array digest covers the sorted sequence of `filename SHA256` lines with LF endings. The directory takes about 70 MiB on this host.
