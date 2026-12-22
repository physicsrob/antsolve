# NEC-2 load fields

Both reference programs echo all four integers and all six real fields on an `LD` card. They store F1–F3 in the load group. The calculation and the structure loading table use the following fields.

| Type | Active real fields |
| --- | --- |
| 0–3 | F1 resistance, F2 inductance, F3 capacitance |
| 4 | F1 real impedance, F2 imaginary impedance |
| 5 | F1 wire conductivity in S/m |

For example, `LD 5 1 0 0 57471000. 1.` loads all segments tagged 1. The trailing `1.` appears in the card echo. It has no effect on the material or the impedance. All fields must still parse as finite numbers, and the backend requires positive conductivity.

At the start of a new load group, `LD -1` clears the previous loads and ignores all remaining fields. A following ordinary `LD` adds a new load. The backend still rejects `LD -1` inside an open group. In that position both historical programs skip the cancellation check and fall through to a series load.

See MAIN and LOAD in [NEC2DX](../compatibility/fortran/README.md) (`dx/nec2dx.f`, lines 299–319 and 5691–5770) and the [1981 reconstruction](../compatibility/printed/README.md) (`nec.f`, lines 222–242 and 5150–5229).

The [dipole controls](../tests/test_load_fields.py) pair each minimal card sequence with one that fills in the unused fields. All nine pairs passed in both profiles, for 36 complete comparisons against the pinned programs. Within each pair the feed, current, power and loading rows were identical. Only the card echoes differed after removing timing variation. Both programs printed 82.9121 + j46.4850 Ω for the tagged conductivity example on the seven-segment dipole and 82.6979 + j46.3060 Ω after clearing a fixed load.

Run from a checkout with both pinned executables under `.build`. Omitting `ANTSOLVE_NATIVE` runs only the Python checks.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ANTSOLVE_NATIVE=.build python -m unittest tests.test_load_fields
```
