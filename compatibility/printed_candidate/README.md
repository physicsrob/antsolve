# Can we measure the backend against the 1981 program directly?

**Yes.** On the same fixed-column bytes, the [1981 reconstruction](../printed/README.md) completes 141 of 150 reviewed inputs. The PyTorch wire candidate produces 106 comparable sets of tables. Its 1981 layout matches 95 reports under the existing [comparison rules](../README.md#what-layout-and-numerical-agreement-mean). The other 11 lack historical disk-storage messages. **All 106 still have a numerical discrepancy**, including a difference in feed impedance. These are observed gaps, with no production tolerance applied.

Use the [batch backend](../__main__.py) on a fixed input with the historical column and presentation choices.

```sh
.venv/bin/python -m compatibility --dialect fixed-bz --layout nec1981 benchmarks/fixed/half.nec
```

The backend identifies itself as Antsolve. The `nec1981` option changes only report formatting. It leaves the mathematical model, solver, capacity and file behavior unchanged. The prior batch defaults are preserved.

## How the study is constructed

The [inventory](../contracts/inventory.tsv) is keyed by family and name. The [fixed inputs](__init__.py) cover the same 150 IDs as the free-field study. A change of serialization can change a number. Within each direct comparison the native input record and the bytes passed to the candidate are identical. Compare the free and fixed studies separately.

| Fixed inputs | Total | Guarded | Candidate declined | Layout matched | Missing storage messages |
| --- | ---: | ---: | ---: | ---: | ---: |
| Generic wire cases | 64 | 2 | 4 | 57 | 1 |
| Height sweeps | 14 | 0 | 7 | 7 | 0 |
| NBS Yagis | 7 | 2 | 0 | 1 | 4 |
| Network examples | 6 | 0 | 6 | 0 | 0 |
| Two-execution dipole | 1 | 0 | 0 | 1 | 0 |
| Control programs | 19 | 0 | 0 | 19 | 0 |
| Additional public files | 39 | 5 | 18 | 10 | 6 |
| **Total** | **150** | **9** | **35** | **95** | **11** |

Six inputs exceed the historical geometry limit, four request the later `PL` card and one does both. The study makes no candidate attempt in those nine cases. Among 35 refusals the first blocking cards are GN (11), SM (7), TL (6), SP (5), NT (2), EX (2), GR (1) and RP (1). A single refusal can hide more unsupported operations.

The [runner](replay.py) rechecks 103 [wire](../historical/README.md), 13 [public](../surfaces/README.md) and six [guide](../printed/README.md) reports by native input bytes, status, stderr and timing-free digest. It executes 19 separately pinned short programs with the same 1981 build. The 106 candidate reports come from fresh PyTorch calls. The candidate never consumes native numerical results. The [saved results](results.tsv) give fingerprints, dispositions and individual measurements.

## What agreed

The independent reader tracks echoed controls, selected segments and connectivity, frequency, headings, units, table order, row widths and sample coordinates. It identifies the program by its banner position and checks the timing fields without comparing elapsed seconds. Other literal fields, including comments and load labels, must agree. A layout match still allows unequal decoded quantities.

* **95 full layout comparisons** have 702 measured tables. Of 2,657,357 decoded fields, 575,542 differ.
* **11 disk cases** add 95 tables. Here 127,764 of 310,277 fields differ. The original lists a file-storage declaration and a factorization timer for each setup, 15 such timers in total. The candidate stores its matrix in memory. For a second comparison the runner verifies the historical [block layout and file records](../historical/README.md), then drops only the verified storage messages and these extra timers. Those 11 remain layout mismatches.
* Across both groups, 142 feed rows and 238,698 total-gain samples were compared. There were **14,022 unequal total gains in 53 reports**. The half-wave dipole differs by 0.01449 Ω in impedance, while every one of its 3,660 total gains agrees. The largest absolute port difference was 0.35057 Ω on the FUNET monopole. The largest relative difference was 0.007347 on the FUNET Yagi. The [unrounded study](../intermediates/README.md) isolates earlier differences in the operator using the later NEC2DX build.

The total-gain count includes nulls. `gain_db` in the summary covers directions within 60 dB of each reference pattern's peak. `RP_field_rel` refers to the complex field vector and retains phase, including finite-range phase. Matching rounded total gain alone can conceal complex-field differences.

## Presentation controls

[MAIN MA789–795](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36) uses a 36-character border and `13A6` after the two-character comment label. Each 1981 comment occupies 103 columns including 25 leading spaces. Later ports use `19A4`, giving 101 columns. A separate [four-build control](comments.tsv) places markers in columns 78, 79 and 80 on six CM records followed by CE. All seven lines print, including those beyond the five saved comment slots. Only the reconstruction retains the final two markers. The test measures the listing, leaving the contents of saved geometry files separate.

[PRNT](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=290) pads labels to a ten-character word. The serialized series and wire-conductivity load lines are 112 characters here and 110 in the later profiles. Both differences matter to strict column consumers. No presentation control changes a physical quantity.

## Replay

Use an existing completed [study directory](../reproduce.md) containing `printed`, `printed-guide`, `historical` and `surfaces`. Use a fresh output path. The offline tests require NumPy and PyTorch and start no Fortran executables.

```sh
.venv/bin/python -m unittest tests.test_printed_candidate
.venv/bin/python -m compatibility.printed_candidate.replay --study .build/compatibility \
  --build .build/reference --output .build/printed-candidate --check
```
