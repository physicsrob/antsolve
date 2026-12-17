# NEC-2 compatibility requirements

**Use the January 1981 guide and listing to define NEC-2.** The [reconstructed program](../printed/README.md) runs the printed source under GNU Fortran. The [archived NEC2DX build](../fortran/README.md) supplies a practical free-field comparison. Keep dialects, capacities and host details with each observation. The [guide table audit](../paper_tables/README.md) and [GM tag conflict](../changes/README.md) show the limits of a single executable reference.

The [requirements matrix](requirements.tsv) covers all **33 published mnemonics**, including continuations, in 142 historical rows. Another 34 rows distinguish later programs. A row describes one behavior or related group of behaviors with an acceptance check. A card can have several rows. This is a work list, with no claim of numerical or textual parity.

| Phase | January 1981 mnemonics | Source |
| --- | --- | --- |
| Comments | CM CE | [Part III, p. 15](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=23) |
| Geometry | GA GC GE GF GM GR GS GW GX SC SM SP | [Guide p. 16](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=24), [DATAGN dispatch](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=95) |
| Program controls | CP EK EN EX FR GD GN KH LD NE NH NT NX PQ PT RP TL WG XQ | [Guide p. 47](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=53), [MAIN dispatch](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=24) |

## Earlier feasibility prototype

These parser counts and the candidate column of the matrix refer to the original prototype. Use the [backend card index](../../docs/cards.md) and [program-level comparisons](../../docs/phase3.md) for current support.

[The inventory](inventory.tsv) joins the 92 original free-field fixtures and 19 control programs in [cases.py](../cases.py) with 39 numerical reconstructions in the [public catalog](../models/cases.tsv). It keeps all 150 files, including failures and multiple jobs. These counts are per file. Some examples share geometry.

| Group | Inputs | Accepted by the free parser | First blocking card |
| --- | ---: | ---: | --- |
| Core | 64 | 59 | GN × 5 |
| Heights | 14 | 7 | GN × 7 |
| Networks | 6 | 0 | TL × 4, NT × 2 |
| NBS and original guide | 8 | 8 | None |
| Control sequences | 19 | 19 | None |
| Public | 39 | 16 | SM × 7, SP × 5, PL × 4, TL × 2, EX × 2, GE, GR, RP |

The 109 accepted inputs use 19 baseline mnemonics. Every accepted EX and RP in this inventory is mode 0. GE on the [Tonna Yagi](../models/free/funet-tonna.nec) is a useful counterexample to a mnemonic checklist. Its wire-to-boom connection involves an interior segment endpoint. The study backend represents wire-end connections, and [the candidate](../program.py) declines this geometry at GE on line 23. A first blocker can conceal others later in the file. A parser success can still meet a reference guard or fail to render. Run `audit --paired` below to see the actual disposition and printed-field comparisons for those same inputs.

* The matrix's **partial** means that the interpreter or renderer covers a subset or has remaining verification work. **absent** means the requested function is unavailable in the current candidate. **difference** identifies a particular mismatch in input policy, scope or behavior. Count these as individual engineering findings. The rows are unequal in size and importance.
* The parser decisions are generated. The matrix classifications are manual assessments of [program.py](../program.py), [geometry.py](../geometry.py), [backend.py](../backend.py), [writer.py](../writer.py), [reports.py](../reports.py) and the [batch interface](../__main__.py). Reassess them when implementation changes. The separate [scorecard](../scorecard.py) measures the paired runs, including other serializations.
* The candidate implements a voltage-driven wire subset. Major gaps include geometry generation and patches, incident fields and receiving patterns, discontinuity feeds, coupling, networks and lines, extended loading choices, special ground options, spherical near scans, normalized and directive patterns, saved structures, plot files and profile-specific diagnostics. An apparently familiar card may select any of these functions.
* The listing comparison needs inputs and outputs together. For example, a source impedance can agree while a voltage scale and all currents differ. The [reader experiments](../lineage/README.md) show this with implied decimals. The [file probes](native.md) show a completed listing with a missing input EN, and another with nonfinite receiving values.

## How to use the matrix

Every file here is UTF-8 with LF endings. The tables are tab separated. Space-separated identifiers in a cell are a list. A dash means no applicable key or no recorded value.

| Column | Interpretation |
| --- | --- |
| id | Stable lookup key, for example `pattern.normal_minor` |
| target | `1981` for historical requirements, `ports` for the three archived programs, `free` for NEC2D and NEC2DX, `nec81` for Sun-4, or `xnec2c` for an external dialect |
| area, cards | Concern and affected mnemonics. Scope can extend across phases. |
| selector | A lexical search key for finding possible examples. This is deliberately weaker than the full behavior. |
| sources | Printed pages, program lines or an external manual, decoded below |
| candidate | Current scope assessment |
| behavior, verification | Required effect or identified conflict, then what to check |
| probes | Focused inputs in [probe_inputs.tsv](probe_inputs.tsv) and [probes.tsv](probes.tsv). Some demonstrate failure. A dash leaves the check to other suites or future work. |

The `selectors` column of both input inventories records a mnemonic and selected integer fields. A suffix like `EX.2` denotes I1, except that `SP.2` uses I2. `RP.X1`, `RP.N2`, `RP.D1` and `RP.A2` identify individual digits of I4, excluding the surface-wave form. Other suffixes mark fields such as a signed soil parameter, screen, crossed line, sweep, normalization, consecutive SC records or cancellation. Omitted trailing fields count as zero. The scanner sees records after a blocker, does not interpret replacement groups and does not infer whether a trigger ran. It is scoped to these reviewed free-field inputs.

`jobs` counts physical NX and EN terminators. `parse` is the whole-file result of `parse_program`. The first exception supplies the one-based line and blocking code, or EOF just past the last line. An `invalid` result describes the candidate's decision. Some such inputs are legal historical operations. Reference probes are counted separately from the public and study fixtures, including deliberately malformed cases and tests that share a deck but start with different files.

### Reproduce from the repository root

These read committed evidence with Python 3.10+ and the standard library.

```sh
python3 -B -S -m unittest tests.test_contracts
python3 -B -S -m compatibility.contracts.audit --paired
python3 -B -S -m compatibility.contracts.audit --show pattern.normal --probes
python3 -B -S -m compatibility.contracts.audit --show ground. --paired
```

`--paired` defaults to [the integrated evidence](../evidence/). It matches the NEC2DX study and canonical public rows by family, name, dialect and SHA-256. It checks for missing inputs and unexpected adaptations, reports guarded cases and shows both layout and printed-value outcomes. A path argument selects another evidence directory. Use the full [scorecard](../scorecard.py) for the other profile and reader checks.

The following commands regenerate parser decisions in memory with the study dependencies installed. Neither runs a solver. To investigate a change, replace `--live` with `--write NEW_FILE` and omit `--paired`, then inspect the diff before accepting a new inventory.

```sh
python3 -m compatibility.contracts.audit --live --paired
python3 -m compatibility.contracts.audit --live --probes
```

See [native.md](native.md) for the 300 reference runs, four grid generations and public plot checks. The 150 fixtures lack GA, GC and GD. The focused inputs supply those and fill gaps in the tracked option values. Together the fixtures and completed NEC2DX probes contain every baseline mnemonic and every baseline selector defined here. Most combinations, limits and error paths remain unverified.

## Source key and interpretation

The historical sources are G. J. Burke and A. J. Poggio, *Numerical Electromagnetics Code*, UCID-18834, January 1981. [The lineage study](../lineage/README.md) records both file digests. These references use the printed edition rather than a later renumbering of the examples.

| Prefix | Source and locator |
| --- | --- |
| G | Printed page of [Part III, User's Guide](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf). Add eight for the PDF page except for pp. 45–46 at PDF 55–56 and pp. 47–48 at PDF 53–54. |
| M | MA line numbers in [Part II, MAIN](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=24) |
| A | DA line numbers in [Part II, DATAGN](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=95) |
| MO | MO line numbers in [Part II, MOVE](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=247) |
| CN, WI | [CONECT](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=85) and [WIRE](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=360) in Part II |
| PA | [PATCH](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=279) in Part II |
| RD | RD line numbers in [Part II, RDPAT](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=303) |
| NT | NT line numbers in [Part II, NETWK](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=262) |
| H | Page of the [1996 Word/Mac revision](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf#page=20), SHA-256 `bd2d988654054a0b08b14b233cf8a159cc75043b9aaebd008a52e093a7b28caf`. The [web GH notes](https://nec2.org/part_3/cards/gh.html) also describe this unofficial card. |
| D, X | Lines in `nec2d.f` and `dx/nec2dx.f` respectively, under the host-adapted sources of the [recorded Fortran build](../fortran/build.json) |
| S, T, B, U, V, F | Same build, Sun-4 `mainsa.f`, `datagn.f`, `datagn2.f`, `rdpat.f`, `nfpat.f`, `fbngf.f` respectively |
| J, K | Same build, `somnec2d.for` and `somnec.for` respectively |
| XNEC | [xnec2c documentation](https://www.xnec2c.org/) and the separately [reserved examples](../models/external.tsv). Eight decks use ZO. The [source comparison](../impedance/README.md) identifies the 4.x spellings and separate 5.0 documentation. |

Guide and listing conflicts need explicit disposition. The guide sets ten sources per voltage type ([pp. 56](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=64) and [175](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=183)). [MA38 and MA63](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=24) allocate and check 30. [G69](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=77) gives blank near counts a default of one. The tested ports print zero rows. Record both rules in any future profile decision.

Two details constrain the historical executable. [MO57](../changes/README.md) increments even a zero tag while the guide preserves it on copies. The same EX ordinal can then select a different wire. [NETWK](../lifetimes/README.md) stores ten voltages for distinct driven network terminals before it checks the combined 30-terminal limit. Apply that smaller limit before a run of the reconstruction, independently of the source count in MAIN. Network declarations alone also fail to identify the active circuit in some XQ sequences.

[Connection tests](../joins/README.md) show that two identical printed GW echoes can lead to different ground connections. Record the expanded endpoints before rounding. Tests of [saved patch subdivision](../patch_join/README.md) reproduce a displacement of 10,000 m in the executable, one metre beyond the guide's description. The patch remains in the numbering.

The [table boundary study](../limits/README.md) resolves a second guide discrepancy. RDPAT retains 1,200 normalized gains in the reconstruction where the guide describes 600. It excludes later samples from the peak search even when they print in the ordinary table. The normalized report recalculates angles, so an angle label can change by 0.01° between tables. Receiving-current truncation prints a warning.

[Saved-geometry controls](../ngf/README.md) distinguish the combined segmentation report from the symmetry of the factored structure. All 15 extensions of a saved wire model agree with full-geometry controls. Changing only the file behind a GF request can change the driven segment and the impedance.

**Avoid historical normalized impedance sweeps over 40 frequencies in these native builds.** [MA53](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=24) allocates 200 values. [MA614–621](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=33) writes four values starting at index `5*i-4`, guarded for a maximum of 40 rows. [MA768–780](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36) allows 50 printed rows. Its row 41 would read index 201. All three ports retain this conflict. This is a source finding. The [fixture driver](../fortran/driver.py) rejects this case before launching Fortran for the audited RP and XQ paths. All four profiles finish the plain 41-frequency control with EX normalization off.

The [diagnostic audit](../diagnostics/README.md) maps all 46 guide IDs to 57 print sites in the recovered program. It includes [bounded declaration and load controls](../diagnostics/controls.tsv). Preserve the selected segment set alongside the echoed card. An out-of-range ordinal on an existing tag can print a load while leaving every current unchanged. Reversing two loads can change warning 28 while preserving those currents.

## Acceptance criteria

Apply these checks to each selected model under the [three-layer acceptance policy](../../ROADMAP.md#how-to-measure-99). The matrix also records diagnostic and edge cases outside the 99% calculation.

1. **Freeze each profile.** Identify the source edition, reader, blank interpretation, numeric precision, dimensions, selected diagnostics, output layout, runtime and side-file conventions. Any adaptation of input or code needs its own digest and result. Keep extensions such as GH, PL and GP out of the 1981 grammar.
2. **Verify interpretation before solving.** Compare physical bytes, field values, units, job boundaries and every ordered request. Check generated geometry, numbering, connections and symmetry before comparing fields. Include malformed and valid unsupported examples. A missing capability should fail explicitly with the affected record.
3. **Check execution by event.** Associate each output with its job, triggering control, frequency, incidence, direction or observation point and source. Check both presence and absence of setup, solve and report events. Include replacement, cancellation, reuse, deferred requests and the first job after NX.
4. **Compare observable results independently.** Require section order, row identities, widths, units and output destinations. For exact listing fidelity mask only explicitly variable fields. Track all differing printed values. For numerical review define separate tolerances by observable and precision before testing, including nulls, phase wrapping and near-zero quantities. Preserve a distinct measurement-validation track.
5. **Check all effects and failures.** Include output and scratch files, independent reuse, precision and framing, warnings, diagnostics, progress through the report, process exit and nonfinite results. Run in fresh private directories. A named side file can exist and contain stale data.
6. **Document the evidence for each claim.** Retain positive, boundary and negative cases plus interactions, with reproducible inputs and the expected disposition for that exact profile. Keep unresolved source conflicts, guarded cases, skipped comparisons and known divergences visible. Reserve the [external catalog](../models/README.md) until dialect and evaluation policy are frozen.
