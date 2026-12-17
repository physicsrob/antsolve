# Public NEC-2 compatibility assessments

A program earns one vote only if it agrees with historical Fortran in **every applicable input profile** on the same attempt. Agreement covers the program's behavior, numerical results, report layout and required external files. Unsupported or unverified programs count as failures. The target is at least 99% of the selected programs. No personal antenna models contribute to these results.

See the [protocol](../compatibility/acceptance/qualification.md), [comparison rules](../compatibility/acceptance/criteria.md) and [development results](phase3.md) for the definitions. These measurements concern compatibility with NEC-2. Physical accuracy requires [other evidence](../compatibility/validation/README.md).

## Current decision

**The independent 99% objective remains open.** Both first attempts fell short. Use `0.1.0.dev6` as the frozen development baseline. The [regression check](../compatibility/acceptance/check.md) tests one new wheel against the recorded outcomes for each input and profile. The [architecture review](architecture-review.md#decisions-after-the-dev6-freeze) keeps the NEC-2 methods in place.

| Public workload | First attempt on unseen inputs | dev6 with original reader | Same wheel and files with reviewed reader |
| --- | ---: | ---: | ---: |
| 105 programs from three sources | [41/105](../compatibility/acceptance/evidence/phase3/qualification/decision.json) | [102/105](../compatibility/acceptance/evidence/phase3/dev6/first/frozen-reader.json) | [104/105](../compatibility/acceptance/evidence/phase3/dev6/first/decision.json) |
| 82 other programs from 27 projects | [66/82](../compatibility/acceptance/evidence/phase3/fresh/decision.json) | [78/82](../compatibility/acceptance/evidence/phase3/dev6/second/frozen-reader.json) | [80/82](../compatibility/acceptance/evidence/phase3/dev6/second/decision.json) |

All four dev6 results are [development replays](../compatibility/acceptance/evidence/phase3/dev6/README.md). Both sets informed the implementation. Keep the sets separate. A future independent assessment needs different public designs, representative source and family coverage, and a registration before running a candidate.

The [dev7 verification](../compatibility/acceptance/evidence/dev7/README.md) reproduced every reviewed dev6 outcome, including the five spot checks. Across 338 public profile comparisons, 337 candidate listings matched dev6 after timing lines were removed and one rejection stayed unchanged. This check adds no independent votes.

## Frozen dev6 baseline

The [registration](../compatibility/acceptance/evidence/phase3/dev6/spot/freeze.md) at Git tag `compatibility-dev6` pins the build, reference executables, reader and rules. A subsequent [spot check](../compatibility/acceptance/evidence/phase3/dev6/spot/README.md) passed **5/5** previously unscored designs in both profiles on the first attempt. This small sample gives a regression checkpoint. The independent 99% target remains open.

## First independent assessment

**41 of 105 programs passed (39.05%).** This was the first evaluation of `0.1.0.dev3` on this selection. The [registration](../compatibility/acceptance/evidence/phase3/qualification/freeze.md) preceded all 186 comparisons. The [decision](../compatibility/acceptance/evidence/phase3/qualification/decision.json) preserves each result by program, reader, family and feature. A compact [failure list](../compatibility/acceptance/evidence/phase3/qualification/failures.tsv) includes the original error streams. Every selected program remains in the denominator, including one where NEC2DX reported a floating-point exception.

| Source | Programs | Families | First passes |
| --- | ---: | ---: | ---: |
| [xnec2c package](../compatibility/acceptance/reserve.md) | 71 | 18 | 8 |
| [wireant](https://github.com/tanganyika/wireant/tree/633e2ebf0f3be9bc489b8fa9a63036ae70f0b5c2/examples) | 18 | 18 | 18 |
| [nec2-rs](https://github.com/CyberDev-space/nec2-rs/tree/00e30cd9ac96749238f4ee32bb4f8cf3102fc9eb/tests/fixtures/decks) | 16 | 16 | 15 |
| Total | 105 | 52 | 41 |

The [static audit](../compatibility/acceptance/evidence/phase3/qualification/audit.json) considered 109 programs before execution. Four needed multiple incompatible ground grids within one historical run. All 105 remaining programs were eligible for free-field NEC2DX. Of those, 81 also fit the January 1981 reader. The [input preparation](../compatibility/acceptance/catalog.md) retained numerical values, control order and requests. The fixed and free forms may differ in spelling, comments and delimiters. The test measures the resulting NEC-2 programs, with editor-specific metadata removed. It does not test those editors' interpretation of the source.

Each native run used the same deck bytes as its candidate. The 33 native ground tables came from the historical generators. The candidate generated its own. The [settings](../compatibility/acceptance/evidence/phase3/qualification/settings.json) and [reference hashes](../compatibility/acceptance/evidence/phase3/qualification/references.json) identify the retained run. The [source index](../compatibility/acceptance/evidence/phase3/qualification/catalog-index.json) records identities and exclusions for the supplementary models. Raw third-party files, executable archives and listings remain in local caches.

## What failed first

The 64 failing programs had five visible failure modes. A rejection early in a deck can conceal a second problem later in that deck.

| Programs | First visible problem | Historical behavior |
| ---: | --- | --- |
| 53 | [Frequency control](frequency-cards.md) | The programs echo a third real field on `FR` but ignore it when computing frequencies. They defer execution until a trigger. |
| 5 | [Arc record](wire-shapes.md) | `GA` consumes only the first four real values. |
| 3 | [Scaling](wire-geometry.md) | The integers on `GS` do not limit the tags to scale. |
| 2 | [Segment direction](wire-geometry.md#connections-and-ek) | A nearly vertical segment's printed azimuth depends on the order of vertex construction and junction averaging. |
| 1 | [Repeated patches](surfaces.md) | A valid symmetric wire attachment subdivides the patch in every copy of the cell. |

## Development on the disclosed cases

An intermediate build at `1ca1666` passed 87 programs. Thirteen of the remaining cases shared a control-order error. A `GE 1` connection changes basis functions at the plane. Electrical ground begins with `GN`. An earlier pattern can run in free space, including [a printed screen with zero wires](terrain.md#a-pattern-requested-before-gn). Other fixes covered [network pivot warnings](network-pivots.md), [near fields inside a wire](near-axis.md), the patch attachment and a [duplicate conductor](wire-geometry.md#repeated-segments). On that aircraft model, tracing the matrix isolated a difference between the historical basis routines for assembly and current reconstruction. Its relative matrix error at 10 MHz fell from 1.49 × 10⁻³ to 7.34 × 10⁻¹⁴.

One public Moxon, `xnec2c-71f582bacaccfa0f`, requests copies at the same position. The line endpoints coincide after the NEC-2 transformations. NEC2DX exits with status zero but signals invalid arithmetic and division by zero, then prints nonfinite values. The backend rejects the singular transmission line. This case remains a failure. The [research log](../compatibility/validation/log.md#duplicate-conductors-and-zero-length-lines) records the separate physical question.

## How much the reader changes matter

The development run at `7a124d0` used the original 186 historical extracts, including the one with diagnostics. Only the candidate wheel changed in the [derived selection](../compatibility/acceptance/evidence/phase3/regression/selection.json). The last three rows below use the **same captured listings**, rescored offline. No output from a different attempt was substituted.

| Execution and reader | Fixed | Free | Joint | Joint percent |
| --- | ---: | ---: | ---: | ---: |
| [Independent, original reader](../compatibility/acceptance/evidence/phase3/qualification/decision.json) | 35/81 | 41/105 | 41/105 | 39.05% |
| [Intermediate development build](../compatibility/acceptance/evidence/phase3/regression/discovery/decision.json) | 65/81 | 87/105 | 87/105 | 82.86% |
| [Integrated build, original reader](../compatibility/acceptance/evidence/phase3/regression/frozen-reader.json) | 80/81 | 102/105 | 102/105 | 97.14% |
| [Integrated build, screen recognized](../compatibility/acceptance/evidence/phase3/regression/decision.json) | 81/81 | 103/105 | 103/105 | 98.10% |
| [Integrated build, numeric warning](../compatibility/acceptance/evidence/phase3/regression/reviewed-reader.json) | 81/81 | 104/105 | 104/105 | 99.05% |

The first reader could not verify a historical `RP 4` screen in free space, even in the reference itself. The next revision verified the explicit zero-wire case and checked the lifetime of deferred observations. Only the screen changed a vote. In the free-field wheel antenna example at 48.8 MHz, a warning read `6.90585522E-11` in Fortran and `6.90585523E-11` in the candidate. Their difference of `1e-19` is one printed increment. The [diagnostic rule](../compatibility/acceptance/diagnostic-policy.md) allows this increment for the squared pivot magnitude. It still checks the step, format, order, frequency and placement exactly. This accounts for the final vote. No impedance, power, gain, current or field tolerance changed.

The reviewed replay passed every applicable profile in 51 of 52 families. Across its passing reports, 939,602 of 80,304,583 printed values differed at display precision. These include changes at deep nulls. All resolved numerical checks passed. The [development replay details](../compatibility/acceptance/evidence/phase3/regression/README.md) identify the wheel, scorers and archives. After the first assessment the models informed the implementation and review, so **104/105 cannot serve as independent evidence of 99% compatibility**.

The [dev6 replay](../compatibility/acceptance/evidence/phase3/dev6/first/parity.json) reproduced all 185 completed listings from `dev4` after excluding timing records. The Moxon rejection stayed unchanged. Both the original and reviewed readers retained their prior decisions.

## Second independent assessment

**66 of 82 programs passed (80.49%).** The [new public set](../compatibility/acceptance/fresh.md) came from 27 projects, with no earlier design selected. It contained 55 families, of which 43 passed every applicable comparison. The [registration](../compatibility/acceptance/evidence/phase3/fresh/freeze.md) fixed the inputs, `0.1.0.dev5` build and scoring code before the first attempt. The [decision](../compatibility/acceptance/evidence/phase3/fresh/decision.json) counts 51 of 60 January 1981 programs and 66 of 82 NEC2DX programs. A single failure in this sample puts the result below 99%.

The search covered 319 files in 28 projects. The [source index](../compatibility/acceptance/evidence/phase3/fresh/source-index.json) accounts for the 237 files outside the selected set. The [profile audit](../compatibility/acceptance/evidence/phase3/fresh/audit.json) excludes 14 of the 82 programs from the fixed profile for size and eight for numeric representation. Both profiles use versioned numerical serializations of ordinary voltage-driven NEC-2 programs. These results say little about unsupported dialects or physical accuracy.

The [failure list](../compatibility/acceptance/evidence/phase3/fresh/failures.tsv) has 25 rows for 16 programs. The [reference index](../compatibility/acceptance/evidence/phase3/fresh/references.json) identifies all 142 original captures, including generator failures.

| Programs | First visible issue |
| ---: | --- |
| 6 | The backend rejected explicit [`EK 1`](wire-geometry.md#connections-and-ek). |
| 2 | Extra fields following the wire conductivity on [`LD 5`](load-fields.md) triggered a rejection. |
| 2 | The native antenna reports had negative total input power. The backend rejected the result. |
| 1 | A voltage source carried an extra value in the sixth real field of `EX`. |
| 1 | The `EN` card contained numerical fields. |
| 1 | The pattern request used 3 for the averaging digit on `RP`. |
| 1 | A [single-frequency impedance request](single-frequency-ex.md) had no final summary in the original Fortran output. The reader could not verify it. |
| 1 | Both [native ground generators](coastal-reference.md) reported underflow on standard error. Capture stopped before either solver could start. |
| 1 | A network terminal carried about 10⁻¹⁵ A. Its derived impedance exceeded the numerical discrepancy limit. |

### What changed on the second set

The [same 142 native extracts](../compatibility/acceptance/evidence/phase3/dev6/second/regression.json) were paired with one execution of `0.1.0.dev6` each. The two replay rows below use exactly the same files on both sides.

| Build and reader | Fixed | Free | Joint | All members of family passed |
| --- | ---: | ---: | ---: | ---: |
| [Independent dev5](../compatibility/acceptance/evidence/phase3/fresh/decision.json) | 51/60 | 66/82 | 66/82 (80.49%) | 43/55 |
| [Development dev6 with the original reader](../compatibility/acceptance/evidence/phase3/dev6/second/frozen-reader.json) | 58/60 | 78/82 | 78/82 (95.12%) | 51/55 |
| [Same files with the reviewed reader](../compatibility/acceptance/evidence/phase3/dev6/second/decision.json) | 59/60 | 80/82 | 80/82 (97.56%) | 53/55 |

The [build comparison](../compatibility/acceptance/evidence/phase3/dev6/second/parity.json) found 21 new listings in place of rejections. Each of the 121 programs and profile combinations that had already produced a listing retained the same output after removing timing lines. The changes cover the [kernel switch](wire-geometry.md#connections-and-ek), [load fields](load-fields.md), [voltage fields](excitation-fields.md), [job boundaries](../tests/test_report_options.py), [signed power](signed-power.md) and [pattern switches](normalized-reports.md). Both passive anapole models give negative total input and radiated power, −15.026 µW and −16.415 µW respectively. Their complex fields agree within the predeclared limits. All 2,701 total gains in each report are at the −999.99 dB floor. This is a [modeling warning](../compatibility/validation/log.md#sign-of-the-input-power-on-closely-coupled-wires).

The original reader could not verify `EX 0` with `I4=1` in a [single-frequency job](single-frequency-ex.md) or `RP 1003` in either profile. The reviewed reader checks the absence of a sweep summary against the requested solves, and requires the individual samples and average on that two-dimensional grid. These changes account for the last two program votes. No tolerance changed. Among the 139 passing profile reports, 83,104 of 32,895,994 printed numerical fields differ at display precision, including 5,826 gain-floor changes.

### Two remaining failures

* **Coastal ground, `fresh-9d773292e6918f6e`.** Both native generators signaled underflow and denormals. The capture rule stopped the reference runs, so the program remains a failure. A [separate native study](coastal-reference.md) used the unchanged grids and found 2,330 matching printed fields in each profile. The dev6 wheel produced those same values. Replacing the failed captures with later outputs would change the experiment.
* **Network terminal, `fresh-8b95a9302c2f85e5`.** The second source sets an imaginary voltage of 10⁻¹⁵ V. At terminal segment 20 the wire currents differ by about 2.9 × 10⁻¹⁹ A near 10⁻¹⁵ A. Division by that current produces an impedance of about 1.84 × 10¹³ Ω. The complex discrepancy is 5.35 × 10⁹ Ω against the existing limit of 2.03 × 10⁹ Ω. Both main feed impedances agree at printed precision. This was the only failing observable in 705 numeric fields. Keep the failure and the tolerance. Chasing a particular floating-point evaluation order has low value here.
