# Public NEC-2 inputs and historical checks

Use **NEC2DX as the first comparison for these 39 decks**. This archived Fortran program completed every input and met all 26 checks selected from the manuals. A second free-field Fortran port, NEC2D, completed every input but missed eight checks. All eight involved surfaces. The test results concern historical compatibility. They cannot establish which model best represents an antenna in the field.

## Start with the wire cases

| Input | Exercise | NEC2DX port impedance, Ω |
| --- | --- | --- |
| [20 m dipole](free/udel-wire01.nec) | 41 segments, 14.2 MHz, free space | 68.7828 − j19.8346 |
| [Vertical](free/udel-wire02.nec) | 21 segments bonded to perfect ground | 36.9883 + j5.94674 |
| [Inverted V](free/udel-wire03.nec) | Two wires over perfect ground, source on segment 21 | 156.312 + j588.108 |
| [Sloping dipole](free/udel-wire07.nec) | Wire ends at 4 and 18 m, perfect ground | 63.7113 + j190.903 |
| [Phased pair](free/udel-wire10.nec) | Two simultaneous sources over perfect ground | 53.7061 − j21.6376 and 28.9203 + j5.34226 |
| [Guide 1–4](free/guide01-04.nec) | Four jobs. Example 3 changes ground, then changes excitation | 106.436 + j9.90546 then 111.117 + j11.0081 for example 3 |

The [complete inventory](cases.tsv) joins [sources](sources.tsv) by source key. Every file under [free/](free/) uses our own comments, explicit decimal points for reals, and the numerical inputs of the identified example. Keep card order, including XQ after RP, source changes and NX. The source_form column describes the upstream material. The free files are our serializations.

The opening `CM` cards identify the author or collection and link to the source.
For archives they also identify the member, page or line range. The
[printed cards](../lineage/printed/) carry the same credits. The input
hashes in `cases.tsv` describe the original replay. The [reader](corpus.py)
verifies the credit block and removes exactly those added lines when
reproducing that replay. All earlier comments and card bytes remain intact.

| Source form | Files | How to locate and verify |
| --- | ---: | --- |
| manual | 7 | Printed input page number in the identified edition. These are manual reconstructions from numerical parameters. Verify the PDF digest and compare the cited page visually. |
| wrapped | 6 | One-based inclusive numeric line range in the [FUNET collection](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec_examples.txt). Join numeric continuations. |
| original | 26 | Exact archive member name or individual filename. The inventory pins each original before reserialization. Replay compares the original and new bytes separately. |

There are **39 files and 44 jobs**, counting NX boundaries. Against the 92 existing free files at Git baseline 64a86ea, there are no duplicate whole inputs by ordered numeric records. One nested job matches [the existing example 1](../../benchmarks/guide/example1_free.nec), leaving 43 additional job sequences. A sequence is not a count of independent antennas. Guide examples 1, 3 and 5 reuse geometry from the earlier suite. Example 5 deliberately restores the source diagnostics, default frequency count and original RP grid. The first 12 guide impedance targets also overlap [earlier numerical checks](../../benchmarks/results/manual.csv).

The record fingerprint ignores CM/CE text, spacing, commas, decimal spelling, the sign of zero and trailing zero fields. It retains order, tags, transformations and control requests. It cannot detect equivalent models after a change of units, segmentation or orientation. The separate SHA-256 columns identify exact bytes, including whitespace.

## Sources and interpretation

**Primary numbering.** Burke and Poggio's [January 1981 Part III, UCID-18834](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf) has ten examples in six decks. Printed pages have an eight-page offset in this scan. The [September 1996 Word/Mac revision](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf) and the [online aircraft case](https://www.nec2.org/part_3/examples/ex7.html) use a different sequence. Use the edition and printed page of each individual checkpoint.

| 1981 input | Page | Details retained |
| --- | ---: | --- |
| [1–4](free/guide01-04.nec) | [97](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=105) | Three NX boundaries, PQ/NE, EX 5 and conductivity change, EK, ground-wave RP 1, receiving PT 2, wire to reflected box patches |
| [5](free/guide05.nec) | [116](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=124) | 78 segments and 11 crossed lines with a final 0.02 S shunt. The 1996 listing confirms the faint minus on TL 5. |
| [6](free/guide06.nec) | [124](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=132) | Cylindrical symmetry, two attachments, CP and successive unit drives. Attachment splits leave 56 patches. |
| [7–8](free/guide07-08.nec) | [134](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=142) | Two incidence angles on a straight wire, ground changes, then the aircraft in a fresh job |
| [9](free/guide09.nec) | [144](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=152) | Sphere with 80 patches, two angular cuts, electric and magnetic scans on each axis |
| [10](free/guide10.nec) | [157](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=165) | Sommerfeld ground at 10 MHz, relative permittivity 4, conductivity 0.001 S/m. WG writes a six-radial screen. GF reloads it for a monopole at absolute segment 73. |

[TEST299](free/test299.nec) comes from David Pinion's submission in the [1996 appendix, p. 124](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf#page=124). Keep its unusual GE 0 followed by GN 1. It is a ground-wave benchmark at 540 kHz.

**University of Delaware.** Mike Markowski, AB3AP, supplies [ten wire and ten patch examples](https://udel.edu/~mm/nec81/examples.tar.bz2). These include a loop, two Yagis, a Moxon, a turnstile, triangles, quadrilaterals, meshed faces, circular polarization, multiple incident angles, two sources and frequency sweeps. His [comparison methodology](https://udel.edu/~mm/nec81/fidelity.html) calls out implied decimals. Treat his published differences as comparisons between programs. The absolute local results in this directory come from the pinned Fortran builds.

**FUNET.** The [public archive](https://www.nic.funet.fi/pub/ham/antenna/NEC/) supplies a wrapped LPDA, monopole, loaded rhombic, KC2MK delta, W7GQ quad and Yagi. The second quad pattern uses the same geometry, so only the complete horizontal case is retained. The listing describes 16 Yagi elements and contains 15 GW cards. The [Sun-4 distribution](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec81.tar.Z) supplies W1JR. Its comment says 423 MHz and FR specifies 432 MHz. Of the five individual files, the Tonna model uses 405 MHz, 19 loads, a boom and four RP requests despite the comments. The four PL cases write plot data to a separate file.

**Reuse.** Only the numerical reconstructions, source pointers, checksums and our own comparison summaries are committed. The original source files and listings remain outside Git. No independent deck license was found for the FUNET and UDel files. Retain credit and check upstream terms before circulating original files. The Ubuntu package copyright document attributes xnec2c to Neoklis Kyriazis and Eric Wheeler under GPL-3.

## Regression and reserved inputs

Use all 39 checked-in decks for regression. The [external inventory](external.tsv) identifies **75 additional decks** in the [Ubuntu xnec2c 4.4.12-2build2 package](https://archive.ubuntu.com/ubuntu/pool/universe/x/xnec2c/xnec2c_4.4.12-2build2_amd64.deb), each paired with its original CSV. The package hash matched the local Ubuntu package index. Members are under usr/share/doc/xnec2c/examples/NAME.nec and data/NAME.csv there. The archive is read as data. No included program is installed or launched.

All 75 numeric-record fingerprints differ from one another and from both input sets above. All 3,175 CSV rows have the expected 17 columns and agree with the requested frequency schedules to 0.000001 MHz. The CSV values are xnec2c outputs, useful as secondary comparisons. We inspected metadata, headers and samples during acquisition. **Reserve the entire source for an evaluation after tolerances and dialect policy are frozen.** Keep the 19 manually assigned families intact if partitioning. The family labels are conservative groups for evaluation. For example, the three cliff variants use identical geometry.

The original records reach 105 or 106 columns. Eight decks include ZO. The set also exercises GA, GH, GD, network groups, multiple sources and GN 2 sweeps. Do not truncate these records or submit them to the archived 80-column readers. They need independent dialect and capacity review. No Fortran or candidate pass rate for this set is implied.

## Reproduce

Run from the repository root. Python 3.10+ suffices for the offline tests. The optional source audit needs gzip and dpkg-deb.

```sh
python3 -m unittest tests.test_public_models
python3 -m compatibility.models.acquire --fetch --extract .build/model-inputs
NEC_MODEL_CACHE=.build/model-sources python3 -m unittest tests.test_public_models
```

Acquisition checks size and SHA-256 before opening any archive. The default is offline. Omit --fetch with a populated cache, or place the 11 files listed in sources.tsv in --cache using their exact local filenames. This study used standard browser downloads because shell DNS was unavailable. The --set originals and --set external options verify either subset separately. Extraction is optional and creates fresh originals/ and external/ subdirectories. The six wrapped and 26 original cases must reproduce the committed free bytes before verification succeeds.

With the [Fortran build](../fortran/README.md) available, the following reproduces the full comparison. Omit --cache to run just the checked-in canonical decks and their fixed-field diagnostics.

```sh
python3 -m compatibility.models.replay --build .build/ubuntu-reference \
    --cache .build/model-sources --output .build/model-run
for name in engines runs comparisons
do
    diff -u compatibility/models/evidence/"$name".tsv .build/model-run/"$name".tsv
done
```

A fresh directory per program and case contains case.nec, case.out, stdin, streams, status and side files. Each executable hash is verified against its build manifest before use. The runner accepts only this reviewed catalog. It uses bounded invocation from the Fortran harness directly because the straight-wire preflight excludes these patch, coupling and Green function examples. These scripts provide no general untrusted-input sandbox. Use the same compiler, runtime and flags when comparing byte hashes.

## Results and limits

- The [engine table](evidence/engines.tsv) pins each executable. The [run log](evidence/runs.tsv) records 179 decisions across the following variants. Three full local replays gave identical summary tables.
- [Published values](published.tsv) capture 26 printed checkpoints. The [comparison table](evidence/comparisons.tsv) contains 78 observations. The three observations per target include split and control diagnostics where indicated.
- Running a comparison produces an evidence table even when historical programs disagree. A zero exit means the study ran to completion. Review the comparison statuses and diffs.

| Variant | Input and program | Observed here |
| --- | --- | --- |
| dx | Free reconstructions, NEC2DX | 39 complete, 26/26 selected checks within limits |
| free | Same bytes, NEC2D | 39 complete, 18/26 within limits |
| dx-raw and original | Upstream bytes, NEC2DX and NEC2D respectively | 26/26 bodies match the corresponding free serialization on each engine |
| sun4 | Fixed columns, NEC-81 Sun-4 | 34 complete. Two TL decks guarded because of network storage. Three NX decks stop reopening case.out with STATUS NEW. |
| split | Sun-4, replace NX with EN and start new processes, carrying fort.20 forward for example 10 | Eight diagnostic jobs reach EN. Example 3 reports segment 0 instead of 5, a zero factor and ten NaN rows in normalized reception. Its factor is retained as `wrong_segment_0` and receives no numerical score. Example 2 aluminum impedance misses by 0.275%. |
| control | NEC-81 network-capacity diagnostic | Two TL decks complete. This build includes the capacity adjustment documented by the Fortran study. |

Sun-4 geometry is A2,I4,I5,7F10.5 and controls use A2,I3,3I5,6E10.3. The fixed writer preserves explicit decimals through column 81 for GW. A successful run requires all NX boundaries, a final EN echo and run-time trailer. Nonfinite values are flagged separately. In runs.tsv segments_patches lists segments/patches per job and ports lists tag/absolute segment/R/X in print order. Vertical bars separate rows. The RP count covers headings labeled RADIATION PATTERNS. Ground-wave field tables have different headings.

The body hash covers the text following the first STRUCTURE SPECIFICATION marker, removing elapsed FILL and RUN TIME lines and normalizing line endings. For a single-job raw pair this also excludes the leading comments. The free-field engines have identical hashes on 26 decks. They differ on **all 13 decks containing patches**. NEC2D gives the same 72.2493 + j1.29972 Ω for a dipole beside a cube and one over a slab. NEC2DX gives 73.4811 + j22.4365 Ω and 98.7383 + j3.50517 Ω. In guide 9, NEC2D gives zero in both selected near-field components and the floor code in the forward direction. The [Fortran study](../fortran/README.md) traces missing patch-vector aliases in one archived source. Quarantine that port for surface comparisons. No solver changes were made.

In published.tsv, job and occurrence are one-based within the input and job respectively. For Z, location is tag,absolute segment. For coupling it is the pair of absolute segments. For receiving normalization it is the intended segment. For scattering and gain it is theta,phi in degrees. For field magnitudes it is x,y,z in metres. Average gain uses the indicated solid angle in multiples of π. Under plane-wave excitation the printed gain column is scattering cross section divided by wavelength squared, in dB. The -999.99 sentinel is recorded as a floor with no numerical dB error.

The screening thresholds are 0.05 dB absolute and 0.001 relative for other quantities, using complex magnitude for Z. These sparse checks protect against major regressions. A complete compatibility test still needs the full report, currents, pattern samples, table order, defaults, side effects and diagnostics.
