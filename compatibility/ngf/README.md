# Which wires can change after GF?

**Keep the saved matrix's symmetry separate from the combined structure's segmentation.** In the [1981 reconstruction](../printed/README.md) and [fixed-column NEC2DX](../lineage/README.md), every tested transform leaves the saved segments in place, including tags, radii and connections. All copies of the added wire count as new unknowns. The combined report gives the full segment count in one cell and a zero symmetry flag, even when both structures have the same symmetry.

For example, `mirror_gr` saves a reflected pair with 14 segments, two sections and 98 complex matrix entries. Reading it with `GF` and applying a fourfold `GR` to a new seven-segment wire gives 28 new unknowns. Both programs report a cell of 42 segments. They drive segment 39 and print 44.4271 − j163.018 Ω. Change just the saved file to the fourfold array in `radial_gr` and the same deck drives segment 53 at 52.5455 − j161.302 Ω. A replay key needs the saved file's identity alongside the input bytes.

## What the listing does

[Part III, p. 91](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=99) gives the rule. [GFIL, GI22–27](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=166) sets `N2` to one past the last saved segment. The [generated fixtures](__init__.py) exercise these paths.

| Suffix | Operation on the added wire | New segments |
| --- | --- | ---: |
| `gs` | [GS doubles coordinates and radius](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=97) from `N2` onward. | 7 |
| `gm` | [GM clamps the start to N2](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=247) when F7 selects saved tag 1. Tag 10 moves by (0.25, 0.25, 0) m and becomes 20. | 7 |
| `copy` | The same GM with one repetition retains 10 and adds 20. | 14 |
| `gx` | [GX reflects](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=313) across x = 0, adding tag 20. | 14 |
| `gr` | [GR rotates](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=314) around z, adding tags 20, 30 and 40. | 28 |

[DATAGN, DA198–215](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=98) saves `NP`, `MP` and `IPSYM` immediately after `GFIL`. It sets the full counts and clears `IPSYM` for `CONECT`, then restores all three values. The NEC2DX source does the same at lines 2671–2692. [MAIN, MA96–107](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) sizes the extension separately, then [passes the saved dimensions to FACGF](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=32). The restoration is a source finding. The file header, storage sizes and segmentation report are measured.

## Controls and limits

The [results](results.tsv) cross each suffix with three `WG` jobs in free space at 299.8 MHz. The initial vertical dipole has seven segments, length 0.5 m, radius 1 mm and x = 0.125 m. `single` saves it alone (flag 0), `mirror` reflects it (+1), and `radial` rotates it into four positions (−1). All wires are disjoint. No job exceeds 56 segments. This leaves joins, patches, ground, loads and out-of-core storage untested here.

For each pair the [runner](replay.py) compares the transform with two independent controls. One reads the same file and explicitly adds the expanded `GW` cards. The other solves every wire from scratch using only `GW` for construction. A one-volt source drives the fourth segment of the final wire. All 15 pairs agree across both controls and both builds at the precision of the compared tables.

`global_gs` tests a plausible mistake by scaling *both* wires in a fresh solve. The feed stays on segment 11 but changes from 51.2313 − j159.317 Ω in `single_gs` to 49.1408 − j154.818 Ω. Explicitly writing both scaled wires reproduces the change.

`decoded_sha256` covers every column of the segmentation, feed, wire-current and six radiation-pattern rows in order, as numeric JSON arrays with polarization labels and signed zero normalized. Finer detail can differ. For example, `GF 1` prints x = −2.563793 × 10⁻¹¹ m for saved segment 8 of `radial_gr` where the explicit wire has x = 0. Both round to zero in the segmentation table.

## Replay

Use trusted local builds and a fresh output directory. The [offline tests](../../tests/test_ngf.py) need only Python's standard library.

```sh
python3 -B -S -m unittest tests.test_ngf
python3 -B -S -m compatibility.ngf.replay --printed .build/printed \
  --control .build/compatibility/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/ngf --check
```

Each program runs three writers, 15 sets of three solves and two global-scale controls. The output directory retains decks, raw reports, executable digests, status and saved files. The runner verifies [record layout and matrix dimensions](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=180) for these fixtures and checks that each read leaves the file intact. Each build reads only its own file. The reconstruction uses `fort.20` and eight-byte integers. NEC2DX uses `NGF2D.NEC` and four-byte integers.
