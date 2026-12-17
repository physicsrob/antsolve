# NEC2DX execution order on a dipole

**A new source can require a solve without a matrix rebuild.** A field request can use an earlier solution, and a later `RP` can print a deferred electric field instead of its own pattern. Count each of these separately when implementing or checking an interpreter.

The [81 generated programs](__init__.py) vary control order on the public [21-segment dipole](../../benchmarks/models/half.nec). The endpoints move up by 0.5 m to clear the ground plane in every job. Each input has one free-field geometry, at most 15 controls including `EN`, at most two voltage sources, two series loads and three steps per sweep. The near grids contain two points. Explicit far grids contain two or six points before clipping. The built-in `XQ` cuts have 91 or 182 points.

## Measured results

Two fresh runs of the [pinned NEC2DX build](../fortran/build.json) reproduced the same [reference data](reference.jsonl), including the timing-independent listing digests. The two candidate backends each matched the ordered events and normalized layouts of 79 jobs. The remaining two jobs completed on NEC2DX. The candidate explicitly rejects `EK` with `NE` and `GN 1` with `NH`.

| Listings | Jobs | Frequency and wavelength pairs | Matrix fills | Feed solves | Current tables | Charge tables | NE | NH | RP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NEC2DX, all | 81 | 146 | 169 | 177 | 176 | 12 | 36 | 27 | 101 |
| NEC2DX, comparable | 79 | 144 | 167 | 175 | 174 | 12 | 35 | 26 | 99 |
| Candidate, NumPy | 79 | 144 | 167 | 175 | 174 | 12 | 35 | 26 | 99 |
| Candidate, CPU Torch | 79 | 144 | 167 | 175 | 174 | 12 | 35 | 26 | 99 |

A feed solve here means one antenna input table for the voltage-source group. The 177 reference tables contain 185 feed rows. A matrix fill means one `FILL` and `FACTOR` timing record. On source-only restarts the candidate reuses the assembled matrix. Its linear solve may factor again internally. The table counts describe visible work and do not establish identical implementation costs.

**44 of 144 printed wavelengths differed** on each candidate backend. At 299.8 MHz NEC2DX prints 1.0000 m and the candidate prints 0.99999 m. The [FR guide](https://nec2.org/part_3/cards/fr.html) specifies the historical default. The [study solver](../../experiments/tensor/wire.py) uses its own velocity constant. The check requires correctly placed positive wavelength fields and exact frequency labels. It reports wavelength differences separately. No impedance, power, current, charge or field values are scored here.

## Cases that distinguish the control paths

The [generator](__init__.py) defines every alias. `EX` drives segment 11 and `EX6` drives segment 6. `FR2` selects 210 and 250 MHz. `FR1` selects 260 MHz. `XQ` is the blank execution card and `XQ1` requests a vertical cut. The [XQ guide](https://www.nec2.org/part_3/cards/xq.html) describes the cuts and which cards cause execution.

| Probe | Sequence before EN | Observed NEC2DX output |
| --- | --- | --- |
| `restart_EX6` | `EX XQ EX6 XQ RP` | One header and fill, two feed solves, then one pattern. |
| `restart_KH` | `EX XQ KH XQ RP` | Two fills and two solves share one frequency heading. `KH` is announced at a frequency heading. |
| `pending_sources` | `EX XQ1 EX6 RP EK XQ` | The cut leaves the source group open. `RP` reuses the first solution. The last solve prints both feeds in order. |
| `pending_loads` | `EX LD5 XQ1 LD15 EX6 XQ KH XQ` | The middle solve uses the previous matrix. The final rebuild lists both loads. |
| `defer_EX6` | `EX FR2 NE EX6 XQ RP RP2` | `XQ` solves twice. The first `RP` prints only `NE` at 250 MHz. `RP2` prints its own two angles. |
| `carry_pattern` | `EX FR2 NE FR1 RP FR2 NH XQ` | The first `RP` prints only `NE` at 260 MHz. Later `XQ` prints `NH` then the pending pattern at each sweep frequency. |
| `replace_PT`, `replace_EX6` | `EX FR2 NE PT NH XQ` or `EX FR2 NE EX6 NH XQ` | Both choose `NH`. Only the first prints a replacement warning. |
| `pending_at_end` | `EX FR2 NE EX6 XQ` | Two solves finish normally. `EN` leaves the pending near request unprinted. |

The distinction comes from two separate decisions in [the archived NEC2DX source](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2dx_src.zip). In the prepared `sources/dx/nec2dx.f`, `IFLOW` controls grouping and `IGO` selects a restart point. See MAIN lines 248–380 for invalidation and grouping, 435–474 for print and near controls, 485–546 for `RP` and `XQ`, and 839–932 for field order and end-of-sweep resets. A nonzero `XQ` preserves the input group. Keep pending source and load cards, the active matrix, the last solution and each pending field request distinct. These results describe the archived port and this closed set of programs.

## Reproduce

From the repository root with the study dependencies installed, the [tests](../../tests/test_sequences.py) and [candidate checks](check.py) use the saved evidence offline.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -m unittest tests.test_sequences
python3 -m compatibility.sequences.check --backend numpy
python3 -m compatibility.sequences.check --backend torch
```

For a fresh native replay, follow the [Fortran build instructions](../fortran/README.md) first. Use a new output directory on every run.

```sh
python3 -m compatibility.sequences.reference --build .build/reference \
    --output .build/sequence-replay --check
```

The [capture command](reference.py) accepts no custom decks. It calls the [isolated driver](../fortran/driver.py) once per program. Each job directory retains the original deck, listing, hashes and process diagnostics. The exact `--check` includes the host-specific build manifest, executable and normalized listing digests. Omit that flag for a different trusted build and inspect its new summary separately.

## Reading the evidence

The first JSON line pins the solver binary and build manifest. Each following line pairs a name and sequence with a deck digest, a [listing digest excluding timing records](../fortran/pilot.py), a normalized layout digest, ordered events and printed wavelengths in metres. The layout digest covers compact ASCII JSON of [the report reader's layout](../reports.py), which preserves line order, headings, spacing and row dimensions while abstracting the banner, timings and recognized result fields.

Each event begins with the one-based echoed control number and a kind. Look up the trigger in `sequence` and carry the last `frequency` value in MHz until the next one. For example, `[6,"NE","NE",2]` in `defer_EX6` means the sixth control, `RP`, emitted two near-electric rows. The [trace extractor](trace.py) checks the actual card echoes and matches grid names to every coordinate in order. Feed entries carry absolute segment and real voltage. Current and charge ranges are inclusive. The extractor verifies tag 1 throughout those tables. The saved observations come solely from NEC2DX. The candidate check compares the interpreter schedule, emitted records and layout against those observations.
