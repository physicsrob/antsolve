# Replaying the January 1981 NEC-2 input cards

**NEC2DX matched all 26 selected values in the original guide at printed precision.** The older NEC2D matched 18. Its other eight measurements all involve surface patches in examples 4, 6 and 9. In each port, switching between the free-field and restored fixed-field reads left every guide listing unchanged after removing timing records. Input formatting cannot explain those eight discrepancies.

Use the [archived NEC2DX build](../fortran/README.md) as a numerical comparison on these examples. Treat the readers here as separate experiments in input fidelity. They run later Fortran code with four reads restored. They do not recover the original CDC executable, demonstrate compatibility for every input or validate antenna performance against measurements.

The separate [1981 reconstruction](../printed/README.md) now executes the source in Part II, including the original file-backed matrix path. The [table audit](../paper_tables/README.md) compares 990 rows from those runs and both restored readers against the scan. The results below remain the controls using the later ports.

## What survives

I found the January 1981 listing and multiple later source distributions. I could not authenticate a publicly retrievable machine-readable copy of the exact 1981 deck.

* The [NTIS 730-page record](https://ntrl.ntis.gov/NTRL/dashboard/searchResults/titleDetail/ADA956129.xhtml) and [455-page record](https://ntrl.ntis.gov/NTRL/dashboard/searchResults/titleDetail/ADA096982.xhtml) both describe technical reports. [LLNL's 2019 report, p. 26](https://ipo.llnl.gov/sites/default/files/2020-08/IPO_TechTransfer_2019_Report.pdf#page=28) describes public availability of NEC-2 without identifying a specific 1981 source file. [Burke's account, PDF p. 13](https://www.osti.gov/servlets/purl/5088865#page=13) mentions distribution of an IBM PC implementation in NEEDS-1.0.
* The [FUNET catalogue](https://www.nic.funet.fi/pub/ham/antenna/NEC/swindex.html) identifies port-specific changes. Even the [Linux source](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2.linux_src.tar.Z) with an April 1980 creation date in its header has `IRESRV=90000` and calls `READMN` and `READGM` in `nec2a.f` lines 125, 222 and 2547. The [Sun-4 notes](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec81.readme.txt) give 8100 as that port's earlier matrix allocation. The [1981 listing, p. 15](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) sets 4000 and `LD=300`. The [parent build](../fortran/build.json) pins all three compiled ports.
* [Part III, p. 115](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=123) describes transferring matrix blocks to files for the 78-segment example 5. Both default builds fit this example in memory. Even exact agreement on feed impedance leaves that original execution path untested.

The primary sources are Burke and Poggio, *Numerical Electromagnetics Code*, UCID-18834, January 1981. Links below use PDF page indexes. The text and results tables use printed pages.

| Scan | PDF pages | SHA-256 |
| --- | ---: | --- |
| [Part II, program listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf) | 443 | `c4c631b86ee6b4f1d4b8d6add4687a515ead0551a6e17b196b78d3361c0dd403` |
| [Part III, user's guide](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf) | 187 | `4510d7981a13f73181e6ad47efb576f87288e0d9467cbb5e09f33e1fe9252bcb` |

## What changed

[Part III, p. 14](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=22) specifies 80-column cards. Geometry uses two integers in columns 3–5 and 6–10, then seven ten-column real fields. Control cards use four integers through column 20, then six real fields. The original reads use unit 5. [restore.py](restore.py) uses the later ports' open input unit 2 and existing format labels. Line numbers in the last two columns refer to their host-adapted sources.

| Read or format | Part II printed page and listing line | NEC2D | NEC2DX |
| --- | --- | ---: | ---: |
| Control read | [16, MA139–140](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=26) | 205–206 | 214–215 |
| Geometry read | [85, DA35](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=95) | 2490 | 2488 |
| GC continuation, three reals | [86, DA65](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=96) | 2523 | 2521 |
| SC continuation, six reals | [87, DA133](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=97) | 2607 | 2605 |
| 136, `A2,I3,3I5,6E10.3` | [26, MA798](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36) | 932 | 942 |
| 42, `A2,I3,I5,7F10.5` | [89, DA272](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=99) | 2756 | 2754 |

The `-i3` programs change just the five lines occupied by the four reads. The `-bz` programs additionally insert the Fortran blank-as-zero descriptor `BZ` in both numeric formats to test the guide's trailing-blank rules. The [build record](evidence/build.json) identifies the source before and after, the exact changed lines, the unchanged include and each executable. The parent binaries, precision, capacities, numerical routines and ground generator are untouched. The ports still read comments with `A2,19A4`. [MA789](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36) used `A2,13A6`.

## What ran

The [transcriptions](printed/) preserve the layout of 155 non-comment records across ten examples, six input files and eleven jobs including the two stages of example 10. CM and CE retain their positions with fresh text. Printer control marks and trailing spaces are omitted. Files use ASCII and LF. These are readings of scans, with the following qualifications.

| Examples | Part III input page | Non-comment records | Notes |
| --- | --- | ---: | --- |
| [1–4](printed/guide01-04.nec) | [97](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=105) | 44 | Three NX boundaries |
| [5](printed/guide05.nec) | [116](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=124) | 28 | Two ambiguous cells discussed below |
| [6](printed/guide06.nec) | [124](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=132) | 20 | Line 6 retains a bare zero in a real field |
| [7–8](printed/guide07-08.nec) | [134](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=142) | 26 | Two scattering jobs |
| [9](printed/guide09.nec) | [144](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=152) | 24 | Sphere with six field scans |
| [10](printed/guide10.nec) | [157](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=165) | 13 | Printed commas retained, including terminal commas |

**Example 5 needs two judgments.** The decimal on line 16, column 16 is missing in this scan. Both endpoints of wire 12 have X = −12.2171 in the [geometry echo, p. 117](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=125), so the transcription supplies that decimal. On line 23, column 24 the sign before 50 looks blank. The [echo of control card 6, p. 118](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=126) gives −50 and the [network table, p. 119](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=127) identifies a crossed line. The file keeps the positive reading. [cards.py](cards.py) changes just that blank to a minus for the guide comparison. Both ports give 42.3251 − j0.448449 Ω, matching [p. 120](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=128). The positive controls give 95.4462 − j59.2937 Ω.

[scan.py](scan.py) checks ink against each of the 80 cells per non-comment record at 200 dpi. Of 2,432 nonblank cells only the supplied decimal lacks ink. No expected blank exceeds the noise threshold. This checks position and spacing. It cannot distinguish two different printed digits. [cards.py](cards.py) separately checks field boundaries and compares ordered numeric records against the [public corpus](../models/cases.tsv). Both restored readers accepted example 10's commas on GNU Fortran 13.3 with `-std=legacy`. That result is compiler-specific.

[guides.tsv](evidence/guides.tsv) records 38 successful runs. The 24 restored runs match their 12 same-port free-field controls after matching the comments and removing only the [timing lines](../fortran/pilot.py). Two more runs use the positive transmission line. Each successful run requires the expected job count, EN and a final run-time record. A zero process status alone is insufficient.

[comparisons.tsv](evidence/comparisons.tsv) uses the [published observation locations](../models/published.tsv), with [1981 transcriptions for examples 1–6](guide81.tsv) replacing the 1996 values. Error is absolute for dB and relative magnitude for other metrics. The existing review thresholds are 0.05 dB and 0.001 respectively. NEC2DX had zero printed error at all 26 points. NEC2D had seven values beyond tolerance and one `-999.99` floor. For example, the box on [p. 112](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=120) gives 180.727 + j217.654 Ω in print and NEC2DX, versus 60.9397 − j198.192 Ω in NEC2D. See the [patch storage analysis](../fortran/README.md) for a source-level explanation.

### Ground table

[Part III, p. 89](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=97) describes a separate SOMNEC run using `3E10.3,I5`. The archived SOMNEC2D uses list-directed input. The restored NEC runs supply the four tokens on [p. 154](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=162) including print flag 1. Free controls use flag 0. All six produce identical binary tables. This tests the ground data, leaving the original SOMNEC parser unverified.

[ground.py](ground.py) validates the soil, record framing and dimensions before checking [60 complex samples](ground.tsv) from pp. 154–156. These cover all four components of grid 1 and the first two ERV rows of grid 2. All agree to the six significant digits printed in 1981. The comparison reads the binary record because the newer text listing shows fewer significant digits. The manual prints only part of the grid.

### Where readers disagree

The [61 diagnostic runs](evidence/probes.tsv) include GC and SC continuations and the expected Sun-4 read error below. Only isolated single-wire probes go to the Sun-4 executable. It receives no networks or NX.

| Probe | Observed effect |
| --- | --- |
| First X field starts with `0.00000000` in column 11 | Both I3 readers see 7 segments. Sun-4 `datagn.f` line 457 uses I4, so its segment field ends one column later. It sees 70, shifting the feed away from the centre and giving 783.421 − j1265.26 Ω. |
| First X field starts with `-.00000000` | Unadapted Sun-4 exits 2 at line 65 with an integer read error. [Inserting one blank after the geometry code](../fortran/driver.py) fixes both probes and gives 82.6979 + j46.3057 Ω on Sun-4. Control cards keep I3. |
| Integer field ends with a blank after 7 | GNU's default gives 7. BZ gives 70, as described on p. 14. |
| Exponent `1.E+1` followed by one blank | GNU's default gives 10 V. BZ gives 10¹⁰ V. |
| Both X coordinates and the EX voltage contain a right-aligned `1` without a decimal | Fixed F10.5 gives 0.00001 m and E10.3 gives 0.001 V. Free input gives 1 m and 1 V. Current differs by a factor of 1000 while impedance agrees. Explicit-decimal controls reproduce each whole listing. |

Keep real decimal points explicit, right-align integers and exponents, and choose the field widths for the target reader. The guide specifies decimal points on real input. The implied-decimal probe documents the behavior of these builds on a nonconforming record.

## Replay

Run from the repository root. The offline tests require only Python. For a native replay use a fresh destination and a trusted [parent build](../fortran/README.md) with NEC2DX. On the recorded Ubuntu host the commands are

```sh
python3 -m unittest tests.test_lineage
python3 -m compatibility.fortran.build --noble --fetch --output .build/reference
python3 -m compatibility.lineage.replay --build .build/reference --output .build/lineage --check
```

Reuse an existing build by omitting the build command. Omit `--fetch` for a populated archive cache. With system GNU Fortran omit `--noble`, supply the same `--fc` to both commands if needed, and omit `--check` when the compiler or host differs. The check compares the four [evidence files](evidence/) byte for byte. Each solver invocation gets a fresh directory under `.build/lineage/runs` with input, raw output, logs, status and hashes. The modified copies stay under `.build/lineage/build`. No historical Fortran source or binaries are distributed here.

Optionally check the Part III scan with Poppler's `pdftoppm` (measured with 24.02.0). Supply the 187-page PDF identified above.

```sh
python3 -m compatibility.lineage.scan .build/model-sources/original.pdf
```
