# When a GM copy changes the feed

**Two complete, successful runs of the same [eight-card input](gm-zero.nec) drive different wires.** Both see the same 21 segments at 299.8 MHz in free space. The difference begins at the tag assigned to the copied wire.

The first wire is 0.5 m long, has tag zero and lies along the Z axis. `GM` copies it to x = 0.35 m with a tag increment of 7. A second `GW` then adds a 0.4 m wire at x = 0.90 m with tag 7. All three wires have seven segments. `EX` drives the fourth segment bearing tag 7 with one volt.

| GNU Fortran build | Tags in wire order | Absolute segment | Feed x | Printed Z |
| --- | --- | ---: | ---: | --- |
| Reconstructed 1981 listing | 0, 7, 7 | 11 | 0.35 m | 110.789 + j46.7252 Ω |
| NEC2DX with restored fixed reader | 0, 0, 7 | 18 | 0.90 m | 43.2299 − j149.792 Ω |

## Two historical conventions

[Part III, pp. 22–23](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=30) exempts copies of untagged wires from the increment. In the [Part II listing, p. 237, MO57](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=247), `MOVE` adds the increment unconditionally. This is row 5422 of the reconstructed NEC transcription. The later port preserves the zero, as seen in lines 5987–5988 of the [restored NEC2DX](../lineage/README.md) source. Both runs use the same I3 geometry fields and blank-as-zero editing.

The [guide's EX rule on p. 53](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=61) and [ISEGNO on p. 216](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=226) count tagged segments in generation order. Both engines obey this rule. A comparison limited to the echoed `EX` or the feed tag would miss the difference.

**Compatibility decision.** Record the zero-tag convention in the profile used to expand geometry. Verify the generated tags and resolved absolute segment before comparing fields. Use the guide exception for NEC2DX and the unconditional increment when reproducing the printed listing. A fixed-column reader alone cannot select the behavior.

## Controls

The [results](results.tsv) cover eight pairs. The first five pairs share the same printed geometry apart from tags.

- `absolute11` and `absolute18` change only the source selection. For either fixed feed, both builds agree on the impedance and every printed current component, magnitude and phase across all 21 segments. Each choice reproduces the corresponding row above.
- `zero_increment` leaves zero unchanged on both builds. `nonzero_tag` starts with tag 1 and adds 6, so both assign tag 7 to the copy and drive segment 11.
- `in_place` moves the original with zero repetitions. The listing drives segment 4 and the later port drives 11. In `twice` two copies precede a final wire tagged 14. The listing creates tags 7 and 14 on successive copies and drives 18. The later port leaves both zero and drives 25.
- `no_last` deliberately removes the final wire. The reconstruction still drives segment 11. NEC2DX cannot resolve tag 7, prints a diagnostic, and exits with status zero before an input-parameter table, final EN or runtime trailer.

## Replay

From an integrated checkout, use a trusted [printed build](../printed/README.md) and [lineage replay](../lineage/README.md). Supply a fresh output directory.

```sh
python3 -m unittest tests.test_legacy_changes
python3 -m compatibility.changes.replay --printed .build/printed \
  --control .build/compatibility/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/changes --check
```

The [runner](replay.py) verifies both binaries against their build records and writes each case to isolated directories. It keeps executable hashes, input bytes, output, logs and status locally. The geometry digest covers parsed segment rows excluding only the final tag. The current digest covers the four final numeric columns in segment order after checking the reported tags. The two digests use JSON arrays of the parsed numbers. These comparisons cover printed precision on these fixtures.
