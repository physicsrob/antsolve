# Voltage-source EX fields

Both NEC-2 programs echo every EX field. For `EX 0` and [`EX 5`](discontinuity.md), F1 and F2 give the real and imaginary parts of the applied voltage. F4–F6 have no effect on either voltage source. For example, the final `0.0002` in `EX 0 2 6 0 1. 0. 0. 0. 0. 0.0002` appears in the echo only. The incident-wave forms of EX still use those fields.

| Supported I4 | Voltage-source behavior |
| --- | --- |
| 0 | F3 is unused. |
| 1 | A frequency sweep prints an impedance summary. Positive F3 gives the reference in ohms. A blank, zero or negative F3 selects the largest impedance magnitude in the sweep. A single frequency produces no summary. |
| 10 | `EX 0` requests the network admittance diagnostic. F3 is unused. |

The two voltage paths join at MAIN label 207 in [NEC2DX](../compatibility/fortran/README.md) (`dx/nec2dx.f`, lines 353–380, 742–750 and 900–925) and the [1981 reconstruction](../compatibility/printed/README.md) (`nec.f`, lines 276–303, 614–622 and 757–782). The shared handling leaves the existing geometry, source and network restrictions on `EX 5` intact.

The [eleven-segment dipole tests](../tests/test_excitation_fields.py) ran ten pairs of controls in each profile. All 40 full listings passed the existing comparison. The original programs printed identical numerical tables within each pair. For a 250 and 300 MHz sweep, F3 values of zero and −75 gave the same peak reference, 124.754 Ω for `EX 0` and 136.207 Ω for `EX 5`. Positive 75 selected 75 Ω for both.

To replay the synthetic decks with the two pinned executables under `.build`, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ANTSOLVE_NATIVE=.build python -m unittest tests.test_excitation_fields
```
