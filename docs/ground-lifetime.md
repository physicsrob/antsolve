# GN 2 table lifetime

The January 1981 NEC listing and NEC2DX keep one [Sommerfeld table](somnec.md) across the input stream, including `NX` jobs. The first matrix setup with `GN 2` reads the file. A later setup with `GN 2` tests the same table against the new complex relative permittivity. An intervening perfect-ground solve leaves the table intact. A [saved system](ngf.md) can carry its own grid. Reading it via `GF` replaces the live table, including for later `NX` jobs. Each new call to `execute` or `simulate` starts with its explicitly supplied input or a fresh grid.

For requested ε and stored εₜ, the acceptance test is **|(εₜ − ε)/ε| < 0.001**. The backend generates the table for the first `GN 2` execution unless the caller supplies one through `simulate(..., ground_table=read_grid(path))`. Native NEC can print earlier solutions before stopping on a mismatch. The backend checks the entire stream in advance and raises `Unsupported` at the offending trigger before returning any results.

## Observed behavior

A seven-segment horizontal dipole spans 14.5 m at a height of 3 m. It has a 0.01 m radius and a 1 V center feed. Unless otherwise specified, the test uses εᵣ = 13 and σ = 0.005 S/m with a grid made at 10 MHz.

| Change | Both native builds |
| --- | --- |
| 10 → 10.01 MHz | Both solve. The relative difference at 10.01 MHz is 0.000568. |
| 10 → 10.02 MHz | Stop before the second solve at a relative difference of 0.001136. |
| 10 → 10.01 → 10.02 MHz | Stop before the third solve. Both steps are checked against the original grid. |
| 10 → 10.02 MHz using a 10.01 MHz grid | Both solve. Each frequency lies within the tolerance of the supplied grid. |
| Change εᵣ to 13.01 or 13.02 | 13.01 solves and 13.02 stops, both within one job and across `NX`. |
| Lossless dielectric with εᵣ = 5 | A 10 → 20 MHz sweep succeeds because ε is constant. |
| Request ε = 125 with supplied εₜ = 125.124 or 125.125 | 125.124 passes. Exactly 0.001 at 125.125 fails before the first solve. |

Table reuse has a measurable effect. The 10.01 MHz feed impedance was 55.2151 + j23.3963 Ω during the narrow sweep. A fresh solve at 10.01 MHz using a grid made there yielded 55.2153 + j23.3926 Ω. Both backend modes reproduced the corresponding printed values.

## Negative conductivity field

For `GN 2 0 0 0 7. -3.`, the first matrix setup converts the imaginary permittivity to positive conductivity using 3 / (59.96 λ). An `FR` change from 12 to 10 MHz before that setup used the 10 MHz value, printed as 1.669 × 10⁻³ S/m. The solver then retains that conductivity through later frequencies. With a grid for 7 − 3j, the sweep to 10.02 MHz completed and the sweep to 10.03 MHz stopped. A separate `FR` change to 12 MHz requested 7 − 2.5j and stopped.

Reissuing the same negative `GN` at 12 MHz gave 2.003 × 10⁻³ S/m, restoring 7 − 3j. This succeeded both within the original job and in a new `NX` job. The standalone grid generator uses the negative field directly and ignores frequency.

## Reproduce

The [diagnostic](../tests/test_ground_lifetime_reference.py) accepts only its 20 built-in probes. It verifies the [1981](../compatibility/printed/README.md) and [NEC2DX](../compatibility/fortran/README.md) executable hashes and runs each generator and solver pair in a fresh temporary directory. The two solvers receive identical deck bytes.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m tests.test_ground_lifetime_reference --build .build > .build/ground-lifetime.tsv
```

Each profile completed 12 probes and stopped for the eight expected mismatches. The backend matched every outcome using the supplied native grids. The 17 probes whose grid corresponds to the first `GN 2` request also matched with automatic generation. Completed listings matched on all decoded numerical fields and the checked layout after timing normalization. On early stops, the script checks the number of earlier feeds, both complex permittivities in the native error, the missing runtime trailer and the backend trigger line. These are controls for a single solver behavior and carry no independent antenna-model coverage weight.
