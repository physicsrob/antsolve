# Does the printed NEC-2 agree with NEC2DX on wires?

**Yes for all 126 feed rows, 4,639 segment current rows and 278,939 total gain samples we compared.** Seven reports also demonstrate why exact agreement needs a matrix storage policy. A weak field can change its last printed digit or move across the `-999.99` floor when the original code factors its matrix on disk. Keep that path as a separate historical reference.

The [replay](replay.py) submits identical I3 fixed-column bytes to the January 1981 [reconstruction](../printed/) and the [NEC2DX reader with BZ blank handling](../lineage/README.md). Both use GNU Fortran on the same host. These are comparisons of related codes at printed precision. They cannot establish physical accuracy, CDC arithmetic or full compatibility with either program. The count of 107 pairs is coincidentally the same as in the [candidate study](../README.md). This experiment has a different denominator and compares only the two Fortran programs.

## Evidence

The [111 inputs](results.csv) consist of the [96 pilot cases](../fortran/README.md) and [15 public wires](../models/README.md). The latter include all ten University of Delaware wire examples and the FUNET monopole, rhombic, delta, Yagi and W1JR. We verified the I3 conversions against their ordered numeric fingerprints. Some pilot jobs reuse guide geometries or change only execution order. The four preflight exclusions were the two 1,066-segment reflectors and the 338- and 380-segment NBS Yagis. Neither program received those four.

| Matrix path in the reconstruction | Paired files | All decoded values agree | Decoded fields | Different fields |
| --- | ---: | ---: | ---: | ---: |
| In memory | 96 | 96 | 3,098,297 | 0 |
| File storage | 11 | 4 | 347,816 | 3,234 |
| Total | 107 | 100 | 3,446,113 | 3,234 |

**Every discrepancy was in a radiation table.** There were 2,329 changes to minor-axis gain and two to vertical gain. The stronger value in each pair was at most −115.06 dBi. These changes include 2,156 transitions to or from the printed floor. The remaining differences were 479 Eθ magnitudes and 424 Eθ phases. Reconstructing both complex field components from printed polar values, the largest relative vector norm error over one pattern was about 6.03 × 10⁻¹⁶.

For example, at θ = 3°, φ = 6° in the [small reflector](../../benchmarks/fixed/reflector_small.nec), the original storage path gave −999.99 dBi for the minor axis and NEC2DX gave −177.85. Both gave −2.52 dBi total. In the [Moxon](../models/free/udel-wire09.nec), the corresponding Eθ magnitudes at θ = 10°, φ = 180° were 9.99677 × 10⁻¹⁰ and 9.99678 × 10⁻¹⁰. Total gain was 3.41 dBi in both.

## Isolating the cause

[MAIN MA66–68](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) sets 300 geometry slots and reserves 4,000 complex matrix entries. For these jobs with no symmetry or reused matrix, [FBLOCK](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=147) selects file storage when N² exceeds 4,000. It fits two blocks of ⌊4,000/(2N)⌋ columns in memory. For each file storage run we checked the printed block counts, widths and final column counts, then verified every unformatted record boundary in units 11–14. The 275-segment Yagi used 40 blocks of seven columns, with two in the last block.

The diagnostic `nec-in-core` changes only that allocation and the three matching COMMON declarations to 90,000 complex values. With the same decks, all eleven file storage jobs and both 63-segment controls then matched every decoded NEC2DX value. The seven differing reports remain in the primary counts. Capacity determines which legacy arithmetic path runs, so preserve the allocation with the expected results.

**Ground tables agree in these Fortran builds.** For all eleven eligible `GN 2` jobs, the two separate SOMNEC generators produced byte-identical floating-point payloads, covering two distinct grid configurations. We verified record framing, grid dimensions and complex permittivity separately before comparing all 2,150 doubles. The reconstruction writes eight-byte dimensions and the control writes four-byte dimensions. At [0.02 wavelengths](../../benchmarks/heights/fixed/hf_02_g2.nec), both pairs returned 77.5447 + j9.79095 Ω. The [author's Python implementation](../ground_reference/README.md) reproduces the negative reactance in the published height table. Supplying the Sun-4 grid leaves that sign unchanged.

## Scope and replay

Use the [printed build](../printed/), [native build](../fortran/README.md) and [restored reader](../lineage/README.md) from trusted build directories. Keep the reader in its original output tree so its manifest can be verified. The offline tests use Python and NumPy.

```sh
python3 -m unittest tests.test_historical
python3 -m compatibility.historical.replay --printed .build/printed \
  --build .build/reference \
  --control .build/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/historical --check
```

Choose a fresh output directory. Each process has a 20-second timeout. The run records executable hashes, inputs, logs, listings, statuses and native side files locally. Three complete replays on this host reproduced [the CSV](results.csv) byte for byte. Use `--check` on a matching host.

- The runner accepts only the hash-pinned fixtures. It limits applied-voltage feeds to ten, network elements and distinct terminals to 30 each, and geometry to 300 wire segments. All selected inputs leave impedance and gain normalization off. Ordinary pattern tables can stream more than 1,200 rows without using the [normalized gain buffer](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=303).
- Both listings must terminate, echo the expected controls and contain the expected geometry and currents. The [report reader](../reports.py) checks table identity, order, labels, widths, drives and observation coordinates. The CSV counts decoded table cells. Its `Z_ohm` column lists the reconstruction's real and imaginary parts in feed order. `blocks` lists count, width and final column count. The two `expanded_vs_*` counts refer to the separate allocation control.
- `printed_sha256` and `control_sha256` cover each entire listing excluding timing lines. The separate `body_equal` comparison starts at the structure heading, trims trailing spaces and excludes timing and file-storage announcements. The banner width, program name and comment padding differ across builds. Body agreement alone does not imply byte-identical output.
