# NEC-2 compatibility study

**Use the [1981 reconstruction](printed/README.md) for historical fixed-column jobs and [NEC2DX](fortran/README.md) for qualified free-field jobs.** We can build and run both locally. The backend supports a subset of wire, surface and mixed jobs. The [solver interface](../docs/solver-interface.md) and [0.1.0rc2 verification](acceptance/evidence/rc2/README.md) cover the installed backend. Modern is the default. The compatibility comparison selects NEC-2 explicitly. Neither [independent assessment](../docs/qualification.md) has met the [99% target](../ROADMAP.md#how-to-measure-99).

The [installable package](../docs/backend.md) now has a [separate development scorecard](acceptance/README.md). [Phase 3](../docs/phase3.md) passes 138 of 150 inventory IDs jointly, with all 288 available model and reader comparisons passing. All ten manual examples run. The [original](acceptance/evidence/phase3/qualification/decision.json) and [second](acceptance/evidence/phase3/fresh/decision.json) assessments are distinct from [development replays](acceptance/evidence/phase3/dev6/README.md). The earlier prototype measurements below are preserved.

Start with the same twelve examples in [1981 fixed columns](smoke/nec1981-smoke.zip) or [NEC2DX free fields](smoke/nec2dx-smoke.zip). Each kit includes the [standalone checker](smoke/check.py) and the [same expected table](smoke/expected.csv). The numerical records agree across these twelve inputs. Each Fortran program reproduced the 21 frequency headings, 22 complex port rows and 16 sampled pattern summaries. See the [fixed](smoke/fixed.md) or [free](smoke/README.md) instructions.

For the larger study, see [reproduction](reproduce.md), [local branches](WORKTREES.md) and the [roadmap](../ROADMAP.md). The suite uses public or generic inputs throughout. No personal antenna is in the acceptance data.

## What we can establish

| Question | Result | Evidence |
| --- | --- | --- |
| Can we run historical Fortran without a system installation? | Yes. Three ports and their ground generators build locally. A fourth solver executable isolates a network capacity problem in the Sun-4 port. | [Build instructions](fortran/README.md), [hashes and flags](fortran/build.json) |
| Can we run the January 1981 program? | Yes, from the printed listing. We recovered 8,005 lines of NEC and 663 of SOMNEC. A GNU host adaptation preserves the original capacities and disk algorithm. There is no authenticated CDC tape or binary here. | [Build and limitations](printed/README.md), [transcription review](printed/review.md) |
| Which reference agrees with the guide? | The reconstruction runs all ten examples, matching all 26 selected checkpoints and 60 complex ground samples. It also matches 10,407 of 11,038 legible cells in 60 selected sections. Nine of 310 total gains differ by 0.01 dB. | [Paper table audit](paper_tables/README.md), [manual editions](lineage/README.md) |
| Is the model set broad enough to reveal surprises? | 39 additional files contain 44 jobs and 43 additional job sequences. These include patch, network, scattering, ground, multiple-source and multi-job examples. Another 75 models are reserved for evaluation. | [Source catalogue](models/README.md), [reserved families](models/external.tsv) |
| Could the earlier prototype replace NEC-2? | No. On the fixed inputs we measured 106 pairs, 95 with matching layout. On free inputs all 107 pairs match the measured layout. Every pair in both studies differs numerically. | [Fixed comparisons](printed_candidate/README.md), [free comparisons](evidence/study/comparison.csv), [tests and gaps](coverage/README.md) |
| How should future physics be validated? | Preserve the legacy results and test separate physical predictions against analytical limits, invariants and measurements. The [NEC-5 manual study](validation/README.md) includes 235 cases per engine plus 33 translation controls. | [Version history](validation/history.md), [deferred experiments](validation/log.md) |

## Choosing the reference

1. **Run the historical source for fixed-column jobs.** The [January 1981 Part II listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf) and [Part III guide](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf) have distinct roles. Keep both when they conflict. A [zero-tag copy](changes/README.md) drives segment 11 in the listing and segment 18 under the guide's rule in NEC2DX. The same EX card gives different impedances. For example 5 the transmission-line sign is hard to read. [Checking both readings](lineage/README.md) against the original echo resolved it.
2. **Run the pinned double-precision NEC2DX** from the [FUNET archive](https://www.nic.funet.fi/pub/ham/antenna/NEC/). The 2002 build notes, capacity and free-field reader distinguish it from the original program. The archived NEC2D and NEC2DX agree on all 81 common wire jobs in the initial pilot after removing timings. Their output bodies differ on all 13 additional files containing patches. The [source analysis](fortran/README.md#provenance-and-limits) found omitted patch storage associations in NEC2D. Quarantine that version for patch comparisons.
3. **Keep independent dialects explicit.** The Sun-4 NEC-81 uses a four-column geometry tag, mixed precision and different files. The 1981 description uses a three-column tag. [Restored builds](lineage/README.md) change only input reads and, in a separate trial, blank handling. The 24 restored guide comparisons reproduced their own free-reader controls after removing timing. The restored reader is a diagnostic. Its numerical kernel remains the later port's.
4. **Check provenance on disputed cases.** At 0.02 wavelength above finite ground the [published table](https://udel.edu/~mm/nec5/dipoleHgtSweep.html) says −j9.2 Ω, while the native Fortran programs give about +j9.79 Ω. The [author's Python NEC-81 code](ground_reference/README.md) reproduces all 42 displayed values, including the sign. Changing only the ground table in Python preserves all 21 displayed values for GN 2. The source and observation controls narrow the remaining question to solver implementation. Physical accuracy remains a separate question.

The historical and fixed-reader NEC2DX builds agree on all 126 feed rows, 4,639 wire current rows and 278,939 total gains in the [wire comparison](historical/README.md). They also agree on every one of 23,547 total gains in the [34 eligible public files](surfaces/README.md). Those samples overlap the wire study. Do not sum them. Individual polarization components, weak fields and sweep state can still differ. The two Fortran programs share source history.

## What the candidate runs

The [batch entry point](__main__.py) accepts a complete file. It resolves an ordered [program](program.py), calls the [unmodified study solvers](backend.py) and emits a [candidate listing](writer.py). The banner identifies NEC-Neo. The default CPU path solves in double-precision PyTorch. NumPy provides a control and the existing optional operator accelerates eligible assemblies. Cartesian near fields and charge use existing NumPy projections. The candidate never dispatches an unsupported job to the historical binaries.

```sh
.venv/bin/python -m compatibility --dialect free benchmarks/models/half.nec
.venv/bin/python -m compatibility --dialect fixed --backend numpy benchmarks/guide/example1_fixed.nec
.venv/bin/python -m compatibility --dialect fixed-bz --layout nec1981 benchmarks/fixed/half.nec
```

Choose the input grammar explicitly. `free` follows the tested PARSIT forms, `fixed` uses I3 with GNU blank-null editing, `fixed-bz` uses I3 with blank-as-zero, and `fixed81` uses Sun-4 I4 geometry with I3 controls. Output defaults to `nec2d` except for `fixed81`. Select `--layout nec1981` for the original 78-column comment payload and load label widths, `--layout nec2d` for the later free-field layout or `--layout nec81` for Sun-4. A layout switch leaves the solver unchanged.

Specify `-o NEWFILE` to create a listing. Invalid and unsupported inputs return status 2. Rendering completes before a destination is opened. The batch path buffers the listing, so choose bounded trusted research inputs. Its study limits are 4,096 segments, 100,000 frequencies per FR card and one million points per grid. These individually checked limits provide no aggregate memory guarantee.

Partial support covers `CM CE GW GS GE FR LD GN EK KH EX PT PQ XQ NE NH RP NX EN`. This includes tag-relative or absolute voltage feeds, selected loads, free space, perfect or simple finite ground, selected pattern modes and thin-wire free-space Cartesian near fields. Combinations matter. The [requirements matrix](contracts/requirements.tsv) distinguishes 142 historical requirements across all 33 original mnemonics and 34 later variants. Important gaps include generated geometry and patches, non-voltage excitation, receiving, Sommerfeld ground, transmission lines and networks, coupling, normalized and directive output, file reuse, plot files, capacities and profile-specific errors.

## How to read the counts

**Historical fixed columns.** The [direct comparison](printed_candidate/README.md) uses 150 file IDs. On nine the 1981 reference would exceed the reviewed profile. Of the 141 reference completions the candidate declined 35. Of the 106 comparable reports, 95 match the layout. The remaining 11 have comparable tables after verifying and setting aside the native disk-storage messages. Across 797 measured tables the candidate differs in 703,306 of 2,967,634 decoded fields, including 14,022 of 238,698 total gains. On the simple half-wave dipole the impedance differs by 0.01449 Ω despite all 3,660 total gains agreeing.

**Free fields.** The main denominator is **150 free-field files and programs**, comprising 92 feasibility inputs, 19 short control programs and 39 new public files. The interpreter accepted 109. Three historical free-field inputs were guarded for a 20-byte token limit, two of them parseable by the candidate. That leaves 147 native completions, 40 explicit candidate rejections and 107 comparisons. These are file counts. A file may contain multiple jobs, many frequencies, one antenna reused in other files or a deliberate order variant.

A [second count of the raw columns](recount.py) bypassed the study report reader. All 142 fixed and 143 free feed impedances differed at display precision. Unequal total-gain samples numbered 14,022 of 238,698 fixed and 17,178 of 244,158 free. The input files overlap, so keep these counts separate.

| Input group | Reference | Inputs | Native completions | Paired layouts matched | Pairs with all decoded values equal |
| --- | --- | ---: | ---: | ---: | ---: |
| [92 inputs and 19 programs](evidence/study/comparison.csv) | NEC2DX | 111 | 108 | 91 | 0 |
| Same free inputs | NEC2D | 111 | 96 | 81 | 0 |
| Widened fixed geometry | Sun-4 | 111 | 102 | 91 | 0 |
| [Additional public files](evidence/public/comparison.csv) | NEC2DX | 39 | 39 | 16 | 0 |
| Same public files | NEC2D | 39 | 39 | 16 | 0 |
| Corresponding fixed inputs | Sun-4 | 39 | 34 | 16 | 0 |
| Exact upstream file bytes | NEC2DX | 26 | 26 | 11 | 0 |
| Exact upstream file bytes | NEC2D | 26 | 26 | 11 | 0 |

These **333 paired listings** repeat examples across builds and serializations. No row with an unavailable reference or an unsupported candidate earns a pass. The independent [initial Fortran pilot](fortran/results.tsv) uses 96 inputs and a shared 1,000-segment cap. The larger study uses NEC2DX's own in-core capacity to include the two 1,066-segment reflectors. The Sun-4 network and NX failures remain explicit. The unmodified Sun-4 binary never receives credit for a result produced by a diagnostic build.

**Separate controls** isolate the input representation. In the [I3 comparison](evidence/columns/comparison.csv), 111 native runs gave 93 paired layouts. Of 108 available comparisons to the original free numbers, 77 had identical numeric input records and identical report bodies. The other 31 had different numeric inputs and different bodies. The largest port shift was 0.00224 Ω on the 15-element Yagi. Rewriting the fixed numbers as delimited tokens without changing their decimal values reproduced the same report bodies on all 105 trials that fit. Six would exceed 80 columns. The [spelling experiment](evidence/transport/comparison.csv) separately recovered 12 of 16 guarded reference runs by removing optional leading zeros, with 11 paired layouts. All these counts are outside the primary denominator.

## What layout and numerical agreement mean

The [reader](reports.py) has no dependency on the candidate interpreter, writer or solver. It associates tables with a job, echoed control number, trigger and frequency. It checks record order, section headings and units, controls, table widths, tag and segment identity, connectivity, drive voltages, observation coordinates, replacement warnings and the remaining literal lines. The program name and CPU measurements can differ. Matrix timers keep their units. In the prototype FILL includes geometry, basis and assembly, and FACTOR includes the combined factorization and backsolve. Some numeric fields are compared as literal metadata, others as decoded numbers. Layout does not establish bitwise or numerical equality.

[27 intentional corruptions](evidence/study/challenges.csv) applied to reference and candidate reports on all three builds were detected in all 162 trials. They include reordered angles, missing sections, wrong ports, units and coordinates, and changes to complex and polarization data. [Additional regressions](../tests/test_boundaries.py) cover malformed numeric columns and comments that resemble report headers.

Run `.venv/bin/python -m compatibility.audit REFERENCE.out CANDIDATE.out`. Exit 2 means invalid or uncomparable structure. Exit 1 means unequal decoded fields or widths. Exit 0 covers only the selected fields. Values compare after decimal decoding, including nulls and polarization codes. They are not a byte-for-byte comparison. The separate error summaries use per-table relative norms, per-feed complex differences and peak absolute differences. Only the gain and polarization summaries restrict directions to within 60 dB of the reference peak. The strict decoded counts still include the excluded samples.

| Observation | Native NEC2DX | Candidate | Implication |
| --- | --- | --- | --- |
| [Guide 1](evidence/study/guide.csv), before its load | 82.6979 + j46.3060 Ω | 82.7014 + j46.3198 Ω | Both solves use one frequency heading. |
| Guide 1 after its load | 92.6979 + j41.9407 Ω | 92.7014 + j41.9547 Ω | The largest relative candidate difference over 13 printed checkpoints is 0.000203. |
| [10 km Yagi](models/free/funet-yagi.nec) at 220 MHz | Reference propagation phase | 38.44° separation | Relative complex far-field error is 0.666. Removing just the *printed* phase-factor difference as a diagnostic gives 0.00768. The primary comparison keeps the entire difference. |

On the 91 original and control comparisons, the largest per-feed relative error was 0.00171 on `parallel_lines`. The largest absolute port difference was 0.261 Ω on `length_100`. On the 16 additional public cases the corresponding maxima were 0.00735 on `funet-yagi` and 0.351 Ω on `funet-monopole`. The existing [study solver](../experiments/tensor/wire.py) uses 299,795,637.69272923 m/s for wavelength. The [Fortran profile](fortran/README.md) uses 299,800,000 m/s. We left both unchanged. Differences at printed precision remain unresolved.

### What the wavelength difference explains

The [frequency controls](frequency/README.md) hold the original candidate reports fixed. On nine single-frequency wire jobs, changing only the *reference input* by +14.550936 parts per million to align nominal wavelengths made seven printed complex impedances coincide. None agreed on both components before the change. The reciprocal shift worsened both port and field differences on all nine. For the 10 km Yagi, the relative complex field error fell from 0.66559 to 0.000133 in the equal-wavelength trial. The complex fields still differed in every case.

This is a sensitivity experiment with 18 deliberately different inputs. It is separate from the earlier diagnostic on printed phase. It supports making constants and units explicit in the profile. Never adjust a user's frequency to make a comparison pass.

The [unrounded comparisons with 1981](trace_1981/README.md) and [NEC2DX](intermediates/README.md) separate geometry, assembly, solution and projection. Supplying PyTorch with the native matrix and right-hand side on 14 historical and 12 port examples yielded relative coefficient differences at most 2.06 × 10⁻¹³. Building the matrix independently raises the maximum to 0.00828. Keep the ordinary Torch solve. Focus next on electrical geometry, assembly and projection. No production tolerance follows from these experiments.

Three capacity controls keep the 1981 matrix and drive unchanged. The program factors the transpose on disk. Compared with the in-memory path this changes 1,098 printed entries while preserving all 6,626 total gains. A threshold or weak component can matter even where the total gain is stable.

### Does the optional PyTorch extension change the answers?

An [independent replay of all 107 canonical pairs](dispatch.csv) compared the candidate against two other paths through the same study code. The [probe](dispatch.py) measured 97 calls to the optional CPU operator across 73 files and 136 matrix builds. The remaining 39 builds used ordinary Torch. Both alternatives preserved all printed impedances, segment currents and total gains across the 107 files.

| Compared with ordinary Torch | Reports equal on all decoded fields | Different fields out of 3,071,276 | Worst relative complex far-field difference |
| --- | ---: | ---: | ---: |
| Torch with optional assembly operator | 90 | 3,105 | 4.84 × 10⁻¹⁴ |
| NumPy | 70 | 5,566 | 9.73 × 10⁻¹⁴ |

The remaining differences include individual field components, phases, polarization tilt and two second-gain entries per path. NumPy also changed two near-electric magnitudes. The relative norm includes every intended direction. Record the backend and dispatch policy in regression results even when the impedances agree. This test measures consistency across implementation paths. All comparisons to Fortran still use the original ordinary Torch listings.

## What the interpreter must preserve

- [81 short control programs](sequences/README.md) distinguish operator setup, solve, frequency header and later output. NumPy and Torch each matched execution and layout on 79. An electric near field with EK and a magnetic near field over perfect ground are rejected. The candidate wavelength differed on 44 of 144 frequency headings. `FR RP` emits three patterns on a three-point sweep. `FR XQ RP` emits only the last. Repeating FR before RP requests all three again.
- [160 lexical trials](grammar/README.md) across five readers produced 136 native completions. The candidate matched all measured drive values and tags in 134. It rejected the 24 native failures and two tab-separated inputs for which the native free readers discarded part of a voltage. Fifteen failures exited with status zero. A [separate fixed-reader study](grammar/README.md#comment-labels-in-the-1981-listing) adds 36 inputs per program. The original stops on all six lower- and mixed-case comment labels. The restored reader and the candidate `fixed-bz` parser accept them.
- [Geometry and loading probes](evidence/boundary/comparison.csv) expose a rotation-dependent join. A 20 μm gap gives 78.182 + j44.4002 Ω in NEC2DX. The 45° rotation gives 35.4371 − j7305.08 Ω. The preflight rejects possible joins the exact-endpoint solver cannot represent, including interior taps. A wire split explicitly at the tap reproduces the unsplit reference impedance. A nonzero series capacitance at or below the legacy omission threshold also triggers a rejection. The prototype prints the global-load label and the measured overlapping-load warning.
- [100 recipes across three builds](contracts/native.md) compare file creation and reuse, extensions and [diagnostic channels](contracts/diagnostics.tsv). Twenty public plot comparisons cover 9,040 rows. The probes reproduced 24 of 46 historical diagnostics. An echoed EN and trailer can occur even when the input lacks EN. Inspect the input, warnings, expected sections, finite values and side files as well as the exit status.

- [46 connection comparisons](joins/README.md) show how rounded endpoint coordinates can hide a different wire graph. [Normalized table limits](limits/README.md) can discard the direction of maximum gain. Match by sample index before checking the printed angle. [Ground boundary controls](joins/README.md#ground-boundary-controls) exercise the candidate’s refusal of near-plane interior nodes and historical order of angle generation.
- [Network controls](lifetimes/README.md) distinguish the declared network from the factorization in use. [Saved matrix controls](ngf/README.md) distinguish old and added geometry. [Saved patch joins](patch_join/README.md) add ten unknowns and preserve the old patch ID. The [load controls](frozen/README.md) show that a selector printed as `ALL` after `GF` can affect only the added segments. The saved resistor still dissipates power.
- The [diagnostic audit](diagnostics/README.md) distinguishes 37 stops, eight continuing messages and one conditional path in the 1981 source. Twelve diagnostic IDs were observed in the reconstruction, 18 more in ports and 16 remain unobserved.
- The [requirement index](coverage/README.md) links cases, refusals, diagnostics and open checks for all 142 historical requirements and 34 later variants. A source observation or rejected deck gives no candidate pass.

## External readers

Both checks compare each consumer to the data its own listing actually contains. They measure the information each consumer retains. Consumer agreement alone cannot establish that the file describes the requested antenna.

- The [plot-antenna 2.4](https://pypi.org/project/plot-antenna/2.4/) parser recovered its expected projection on [259 of 263 study pairs](evidence/study/reader.csv). Four loop pairs failed on touching fixed-width fields. All [70 public pairs](evidence/public/reader.csv) triggered the same assertion in both outputs. The parser interprets the `VERT. HOR.` headings using a different angle convention. The study leaves the native headings intact. This reader also collapses repeated frequencies and omits extra feeds.
- The [LSL 4.0.1](https://pypi.org/project/lsl/4.0.1/) reader definitions recovered the first feed following each frequency heading on all [263 study](evidence/study/lwa.csv) and [70 public](evidence/public/lwa.csv) pairs. They recovered the first eligible pattern on 306 pairs. Twenty-one had no pattern and six first printed a pattern at another frequency. This projection uses an integer upper-hemisphere grid and can omit samples. The [probe](lwa.py) loads the four required definitions verbatim from the pinned distribution using Python's syntax tree. It bypasses package setup and telemetry. We did not run the whole application.

## Deferred physics

The [NEC-5 investigation](validation/README.md) covers the supplied 60-page report, changes across releases and how to compare different source and mesh conventions. Only NEC-2 derivatives were executed. A close two-wire line and a stepped dipole already expose large physical errors shared by multiple implementations. In one case the NEC-2 power budget reports 99.68% efficiency while integration of the far field yields 178.16% of accepted power. Keep both observations. The [research log](validation/log.md) sets out independent controls and criteria for later work, including low frequencies, tapered conductors, junctions, measurements and ground.

The archived numerical experiments remain available. See the [reviewed backend](../docs/architecture-review.md) and [roadmap](../ROADMAP.md) for current priorities. Changes to physics stay in the research log.
