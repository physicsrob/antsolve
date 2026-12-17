# Joining a wire to a saved patch

**Keep the original index, suppress its current and append four patches after every user patch.** The [1981 reconstruction](../printed/), [fixed NEC2DX](../lineage/) and [free NEC2DX](../fortran/) agree on this behavior. The old patch moves to **z = 10,000 m**. [Part III, p. 92](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=100) gives 9,999. [Part II, PA189](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=279) sets 10,000.

The [geometry format, DA301](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=99) cannot fit `10000.00000` in `F10.5`. All three builds print `**********` for that coordinate. We chose 14.99 MHz so [the current table, MA890](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=37) can resolve the discrepancy. At a wavelength of 20 m, `F7.3` gives `500.000` for the observed coordinate. The guide value would give `499.950`. Read by column. The y and z values touch in `0.000500.000`.

## Four comparisons per build

[The writer](__init__.py) saves a closed 2 m cube centered at the origin in free space, with six square faces, 12 equations and 144 complex factor entries. Patch 2 is the top face at (0, 0, 1) m. Each `GF` run adds a vertical seven-segment wire of length 7 m and radius 0.02 m. A one-volt source drives segment 4. Each direct solve defines the same nominal faces and wire from scratch with `SP`, `SC` and `GW`.

| [Case](results.tsv) | Change | GF connection | Appended IDs | New unknowns | Max old tangential magnitude (A/m) | Input impedance (Ω) |
| --- | --- | ---: | --- | ---: | ---: | --- |
| `up` | First end at top center | 10007 | 7–10 | 17 | 3.3758 × 10⁻²⁰ | 294.378 + j468.588 |
| `down` | Last end at top center | 10007 | 7–10 | 17 | 6.6056 × 10⁻²⁰ | 294.378 + j468.588 |
| `extra` | Add six faces of a second cube centered at (5, 3, 0) m | 10013 | 13–16 | 29 | 7.5058 × 10⁻²⁰ | 287.427 + j476.703 |
| `gap` | Same two cubes, raise wire 1 m | 0 | — | 19 | 4.5459 × 10⁻⁶ | 38.0901 − j240.901 |

The second cube breaks the symmetry of the first two cases. With the gap, patch 2 remains active at z = 1 m. Making contact adds [ten unknowns](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=99), eight for the four new patches and two to suppress the old patch current. [CONECT, CN127–163](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=87) encodes 10,000 plus the first new patch index on the joined end. The final `down` row prints segment 7 and connection 10007 together as `710007`.

In direct construction the original face is replaced in place by patches 2–5, connection 10002, and later faces shift three slots. Each new patch has area 1 m². The centers follow (+,+), (−,+), (−,−), (+,−) at offsets of 0.5 m on each axis, with tangents along +x and +y. The [runner](replay.py) checks every center, normal, area, tangent, ID and wire connection before matching active currents by center.

Every feed and wire-current field agrees with the direct run at printed precision. All matched surface-current fields also agree for `extra` and `gap`. Each single-cube comparison differs in 18 magnitude or Cartesian values and six phases. The largest absolute current difference is 1.4 × 10⁻¹⁹ A/m. Raw phase differences reach 279.46° where magnitudes are at most 1.2191 × 10⁻¹⁹ A/m. The table records these differences without a tolerance or phase wrapping. This coarse model tests compatibility only.

## Boundaries and replay

The [input checks](__init__.py) pin nine decks, compare fixed and whitespace field values, bound the single join and limit storage. The largest system has 41 unknowns and uses 1,681 complex entries. No duplicate join, double-ended patch connection or connection to an earlier subdivision was attempted. Each build reads only its own freshly written file after a byte digest check. The two NEC2DX readers share a solver.

Two ports remain source-only for this test. The [NEC2D tangent-storage warning](../fortran/README.md#surface-patch-warning) applies. [Sun-4](../fortran/) and NEC2D both set 10,000 in `datagn2.f` line 210 and `nec2d.f` line 6900 respectively. Sun-4 also has two hazards in the archived sources.

- `datagn2.f` lines 412 and 420 increment `NPCON`, and `cmset.f` line 168 uses it. `mainsa.f` line 220 sizes the extension using `NPCOM`, an unassigned implicit integer. This risks omitting two constraints. [MA97](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) and NEC2DX line 166 use `NPCON`.
- `mainsa.f` line 139 aliases `T2Z` to `ICONX`. The saved patch records instead pass `ITAG` through `mainsa.f` line 851 and `datagn.f` line 323, written by `fbngf.f` line 558 and read by `datagn2.f` line 782. That path risks losing the vertical tangent component on the sides of the cube.

Use trusted local builds and a fresh output directory. The 27 native calls leave all decks, raw listings, logs, status and saved files there. The TSV includes both listing hashes excluding timing. [Offline tests](../../tests/test_patch_join.py) use the standard library.

```sh
python3 -B -S -m unittest tests.test_patch_join
python3 -B -S -m compatibility.patch_join.replay --printed .build/printed \
  --build .build/reference --control .build/compatibility/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/patch-join --check
```
