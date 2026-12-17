# Normalization and table limits

**Preserve request order and sample identity through reporting.** A normalized table can omit the strongest sample, print a different angle for the same sample or contain undefined values when the ordinary table is finite. These tests use one seven-segment wire in free space. They exercise the [1981 reconstruction](../printed/README.md) and [three native ports](../fortran/README.md). All solver sources are unchanged.

## A peak outside the saved samples

Run [two-cuts.nec](two-cuts.nec) on the reconstruction. The horizontal dipole lies along x. The first cut at φ = 0° has 1,200 points from θ = 70° to 81.99°. Its peak is **−9.15 dB**. The second cut at φ = 90° reaches **+2.14 dB**. The report prints both ordinary cuts, silently retains just the first for normalization and gives −9.15 dB as the normalization factor. The normalized table ends before the stronger cut.

The [1981 guide, p. 81](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=89) describes a limit of 600 in the demonstration program. [RDPAT RD14 and RD22](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=303) allocate 1,200. [RD126–138](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=304) skips the update to the maximum after reaching capacity. The [output loop](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=305) caps the normalized count and fills three columns down the page.

| Program | Normalized rows for requests of 600 / 601 / 1,200 / 1,201 | Ordinary / normalized in two cuts |
| --- | --- | ---: |
| 1981 | 600 / 601 / 1,200 / 1,200 | 2,400 / 1,200 |
| Sun-4 NEC-81 | 600 / 601 / 1,200 / 1,200 | 2,400 / 1,200 |
| NEC2D | 600 / 601 / 1,200 / 1,201 | 8,000 / 4,000 |
| NEC2DX | 600 / 601 / 1,200 / 1,201 | 40,000 / 20,000 |

The [generated two-cut decks](__init__.py) adapt the number of points and angular step to each build. The free-field limits use four times `MAXSEG` (`nec2d.f` line 7165 and `dx/nec2dx.f` line 7156). Sun-4 keeps 1,200 (`rdpat.f` line 38). All four use the first cut's peak. This is an automatic total-gain normalization test on a fully printed grid. Explicit factors, other polarizations and skipped directions need separate checks.

[Fractional steps](fractional.nec) expose a second problem in just 21 samples. At θ = 70° with step 0.00075°, the last ordinary angle prints 70.01° in the reconstruction, NEC2D and NEC2DX. The same sample reads 70.02° in the normalized table. The [ordinary loop](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=304) adds the step repeatedly. The normalized table calculates start plus index times step. NEC2DX changes 260 angle labels among 20,000 retained samples in the longer test. Match by execution, request and ordinal. Check each printed coordinate independently, including the arithmetic precision used for that table.

## Receiving current and impedance

[Part III, pp. 176–177](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=184) lists 200 receiving samples and 50 normalized impedances. Two different boundaries matter here.

* Sending 201 incidence angles with `PT 2` prints 201 current rows, a truncation warning and 200 normalized rows. In the reconstruction and both free-field builds the factor is 3.2773 mA. The final current is larger at 3.2834 mA.
* A plain 41-frequency sweep completes on all four builds. A 40-frequency normalized sweep prints 40 impedances. [MAIN MA614–621](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=33) writes four values at index 5i − 4 into `FNORM(200)`, stopping after row 40. [MA768–780](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36) permits up to 50 rows on read. Row 41 starts at 201. The [fixture driver](../fortran/driver.py) rejects these normalized sweeps before launch for the audited `RP` and `XQ` sequences. All four corresponding rows are guards, with no native observations.
* Sun-4 stores receiving current only for `PT 9` (`mainsa.f` lines 979–980) while the normalized report reads it for flags 2 through 7 (line 1102). On this build both `PT 2` runs use a zero factor and print nonfinite values in all 200 normalized rows. The values depend on unwritten storage. Sun-4 automatic impedance normalization also leaves the admittance scale at 10⁶⁹ S (lines 337, 479, 938, 1184–1186) and prints 40 infinite VSWR values. An explicit 50 Ω gives 0.02 S and finite values. Keep these observations separate from portable acceptance criteria.

The driver also guards positive `GE` F1 on Sun-4. `datagn.f` line 338 would write to an argument supplied as a parameter (`mainsa.f` line 62). The [guard test](../../tests/test_limits.py) stops at input preparation. The driver is scoped to reviewed fixture sequences.

## Replay

[Results](results.tsv) cover 48 decisions across 12 designs per program. They include 44 native reports, of which three contain nonfinite values. `truncation` means an explicit truncation message. `angle_changes` counts different displayed directions between paired ordinary and normalized rows. Hashes distinguish input, actual serialized deck and listing excluding timings. Choose a new output directory.

```sh
python3 -B -S -m unittest tests.test_limits
python3 -B -S -m compatibility.limits.replay --printed .build/printed \
  --build .build/reference --output .build/limits --check
```

The [runner](replay.py) verifies row counts, peak selection and column order. For each radiation sample it checks independently generated angles and the difference of separately rounded dB values. Native replay also compares the complete evidence file, including fingerprints, with the committed version.
