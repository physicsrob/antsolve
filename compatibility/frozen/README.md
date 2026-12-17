# What does ALL mean after GF?

**A broad `LD` prints `ALL` but loads only the added segments.** The [1981 reconstruction](../printed/), [fixed NEC2DX](../lineage/) and the free readers of [NEC2DX and NEC2D](../fortran/) agree. Network terminals can span the saved and added wires. Preserve the load selector printed in the report and track the actual loaded segments separately.

Two parallel 0.5 m dipoles are 0.35 m apart in free space at 299.8 MHz. Each has seven segments and a 1 mm radius. `WG` saves the first dipole with or without 9 Ω on segment 4. `GF` restores it and `GW` adds tag 2, segments 8–14. The one-volt source drives segment 4 in these [load controls](results.tsv).

| Case | Later 5 Ω selection | Input impedance (Ω) | Structure loss (mW) |
| --- | --- | --- | ---: |
| `bare` | None | 104.505 + j50.6878 | 0 |
| `broad`, `absolute`, `tagged` | `ALL`, absolute 8–14, or tag 2 ordinals 1–7 | 100.893 + j51.7434 | 0.12501 |
| `global` | `ALL` without GF, both wires | 119.976 + j49.4907 | 0.66771 |
| `saved` | None, 9 Ω already saved | 113.505 + j50.6878 | 0.29121 |
| `saved_broad` | `ALL` with 9 Ω already saved | 109.893 + j51.7434 | 0.41394 |

`broad` and `saved_broad` have byte-identical reader decks. The latter still dissipates power in the saved resistor even though the load table lists only `ALL` at 5 Ω. [LOAD, LO52–63](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=234) starts its search at `N2`, the first added segment. A nonzero tag searches that suffix. An explicit absolute range starting on a saved segment fails before the search. These paths explain the [earlier diagnostics](../contracts/probes.tsv) 26 and 15 respectively. The probe uses explicit zero endpoints for `ALL`.

## Independent checks

The [runner](replay.py) tests eight possible load assignments from the printed wire currents and structure loss alone. It uses [½ Σ R |I|²](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=34) with the [fixed impedance scaling](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=235) and half a last printed digit about each nonzero measurement. With or without the 9 Ω resistor, the possible 5 Ω scopes are neither wire, either one, or both. Exactly one of these eight assignments fits each solve.

`nt` and `tl` connect saved segment 4 to added segment 11 and drive 4. `nt_loaded` and `tl_loaded` retain both loads and drive 11. The [terminal balance check](../lifetimes/balance.py) uniquely identifies the intended reciprocal network or straight 50 Ω line among five alternatives in every run. The largest node mismatch is below 0.194 µA, within the rounding bound. The [guide permits these connections](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=99).

Each [input](__init__.py) has a fresh direct two-wire control with explicit load ranges, absolute port IDs and explicit 0.35 m line length where applicable. Feed, all 14 currents, both terminals when present, input and radiated power, structure loss and efficiency match at printed precision. `tables_sha256` covers those tokens in JSON order. The straight line's printed network loss differs by at most 6.939 × 10⁻¹⁸ W. Both values remain in the TSV. Every `GF` call leaves the fresh same-build input file byte-identical.

## Replay and limits

Use trusted builds and a fresh output directory. Four programs each run two writers and eleven pairs. The checks pin the decks and saved files, verify the stored load record, and limit the fixtures to two disjoint seven-segment wires, two loads and one two-port. Sun-4 is excluded due to its [network dimension mismatch](../fortran/README.md) and the [unassigned NPCOM in extension sizing](../patch_join/README.md#boundaries-and-replay). The separate network-capacity control retains the latter risk. No patches or foreign saved files enter these runs.

```sh
python3 -B -S -m unittest tests.test_frozen
python3 -B -S -m compatibility.frozen.replay --printed .build/printed \
  --build .build/reference --control .build/compatibility/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/frozen --check
```
