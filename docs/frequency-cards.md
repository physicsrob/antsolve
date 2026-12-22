# NEC-2 frequency cards

Both historical programs echo all four integer and six real fields on an `FR` card. The frequency schedule uses I1 (spacing), I2 (count), F1 (first frequency in MHz) and F2 (step or multiplier). **F3 has no effect on the endpoint.** The same holds for I3, I4 and F4–F6. These fields still have to parse as numbers.

| FR card | Frequencies printed in the report, MHz |
| --- | --- |
| `FR 0 3 0 0 220 10 240` | 220, 230, 240 |
| `FR 0 3 0 0 220 10 360` | 220, 230, 240 |
| `FR 0 3 0 0 220 0 360` | 220, 220, 220 |
| `FR 1 3 0 0 200 1.1 355` | 200, 220, 242 |

Put `FR` before the first action that should use the new frequency. Antsolve
warns when `FR` follows the last action in a job and names the frequency
actually used. Without an earlier `FR`, an ordinary deck starts at
[299.8 MHz](https://www.nec2.org/part_3/cards/fr.html). On imported decks
check both card order and the electrical size of the segments. The
[NEC-2 modeling guide](https://www.nec2.org/part_3/secii.html) recommends
ordinary segment lengths below about a tenth of a wavelength.

An FR card sets a pending request. A later FR replaces it. EN or NX ends the job without running an unused sweep. An I2 of zero selects one frequency. For multiple frequencies, NE or NH waits for a trigger such as RP. After a completed sweep the last frequency remains active. The backend validates every frequency used by a calculation before doing any matrix work. A blank FR can be discarded or replaced without an attempted zero-frequency solve.

For additive spacing, the [1981 reconstruction](../compatibility/printed/README.md) adds F2 to the preceding frequency at each step (`nec.f`, lines 140–184 and 464–474). [NEC2DX](../compatibility/fortran/README.md) uses F1 plus the zero-based index times F2 (`dx/nec2dx.f`, lines 214–261 and 574–588). Both multiply the preceding frequency by F2 for I1 = 1.

The [15 small dipole controls](../tests/test_frequency_cards.py) passed all 30 paired comparisons using the unchanged [report criteria](../compatibility/acceptance/criteria.md). Run the focused tests from the checkout with both pinned historical builds available under `.build`.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ANTSOLVE_NATIVE=.build python -m unittest tests.test_frequency_cards
```

Without `ANTSOLVE_NATIVE` the tests run against the recorded schedules and skip launching Fortran.
