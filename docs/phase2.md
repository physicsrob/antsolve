# Phase 2 compatibility results

The [installable backend](backend.md) passes **137 of 150 development models in both profiles**, up from [111 in Phase 1](phase1.md). This includes every smoke test, all 12 public surface models and examples 1 through 9 of the NEC-2 manual. The [independent release assessment](../compatibility/acceptance/qualification.md) is still ahead. No personal antenna contributes to these scores. The [source-integrity test](../tests/test_public_models.py) reads the 75 reserved decks and their CSVs to verify the acquisition catalog. None of the 75 was simulated or scored.

## What passed

A model passes when the same run agrees in behavior, numerical results and printed layout under the [declared comparison rules](../compatibility/acceptance/criteria.md). The fixed profile uses the [reconstructed 1981 Fortran](../compatibility/printed/README.md). The free profile uses [NEC2DX](../compatibility/fortran/README.md). For each profile the candidate and reference receive identical bytes. The final column requires the same model ID to pass both. The regression check preserves every individual passing pair from the earlier baseline.

| Development suite | 1981 fixed | NEC2DX free | Both, Phase 1 | Both, Phase 2 |
| --- | ---: | ---: | ---: | ---: |
| [Smoke](../compatibility/acceptance/evidence/phase2/smoke/scorecard.tsv) | 12/12 | 12/12 | 11/12 | **12/12** |
| [Inventory](../compatibility/acceptance/evidence/phase2/inventory/scorecard.tsv) | 140/150 | 141/150 | 111/150 | **137/150** |
| [Public examples](../compatibility/acceptance/evidence/phase2/inventory/summary.tsv) within the inventory | 33/39 | 33/39 | 17/39 | **33/39** |
| Diagnostic cases within the inventory | 107/111 | 108/111 | 94/111 | **104/111** |
| [Seeded wire variants](../compatibility/acceptance/evidence/variants/scorecard.tsv) | 192/192 | 192/192 | 192/192 | **192/192** |

Public and diagnostic cases partition the inventory. The smoke kit overlaps the inventory. The variants sample 12 known wire families. Keep these suites separate. Each multi-job manual deck counts once.

All [81 NEC2DX control sequences](../compatibility/acceptance/evidence/phase3/dev6/backend_replay.py) also passed the complete listing comparison, including the two near-field cases declined in Phase 1. The [fixed-topology Yagi experiment](gradients.md) reproduced its earlier gradients and optimization result, with realized gain increasing from 6.955 to 9.032 dBi. Both experiments are diagnostics.

**The development score is 91.33%.** Twelve models lack a usable historical run in one profile. Of the 138 with both references, only guide 10 remains unsupported. All 150 stay in the denominator. That conditional count and the regression suites cannot establish the 99% goal on representative unseen models.

## What changed

* The backend [generates and reads Sommerfeld grids](somnec.md), evaluates [wire interactions and fields over ground](ground.md) and supports [cylindrical ground-wave samples](ground-wave-kernel.md). It uses the historical approximation and normalization rules. Scalar Python computes the adaptive contours. PyTorch handles interpolation, matrix assembly and the solve. No Fortran runtime, PyNEC, SciPy or compiled project extension is required.
* The [surface adapter](surfaces.md) expands geometry and center contacts. The [mixed system](mixed.md) solves wire and patch currents together and combines their complex fields. The [cube experiments](mixed-controls.md) test ground, networks and fields independently. An incident plane wave can drive a structure without a voltage feed.
* The job interpreter handles [incident sweeps](incident-kernel.md), [coupling](coupling.md), [discontinuity feeds](discontinuity.md), [network diagnostics](networks.md), [normalized gain](normalized-reports.md), [impedance sweeps](../tests/test_impedance_reports.py) and [receiving tables](incident-reports.md#receiving-summaries) within the [documented bounds](backend.md#current-scope). The same results drive the Python API and both report layouts.

The [independent reader](../compatibility/acceptance/README.md) verifies 140 fixed and 142 free reference listings against themselves before considering the candidate. This check isolates unsupported report formats. In the passing comparisons, 13,600 of 3,657,080 decoded values differ in fixed output and 15,135 of 3,783,492 in free output. These include 5,311 and 6,460 changes across the gain floor, respectively. [Per-observable measurements](../compatibility/acceptance/evidence/phase2/inventory/observables.tsv) retain the error, allowed limit and location. The rules still check the complex field at a null.

## Checks below printed precision

The native experiments use instrumented reference programs on controlled inputs. Counts below cover separate diagnostics and earn no additional votes. The comparison measures agreement with historical algorithms. Physical accuracy remains a [separate research question](../compatibility/validation/log.md).

| Evidence | Scope and result |
| --- | --- |
| [Ground grids](../compatibility/acceptance/evidence/phase2/grid-proof.tsv) | 45 media and 48,060 complex entries per reference generator. Maximum absolute error below 6.31 × 10⁻¹⁰. Interpolating native grids reproduced all 182,160 checked complex components exactly. |
| [Table lifetime](../compatibility/acceptance/evidence/phase2/lifetime.tsv) | 40 profile runs. Both builds and the candidate agreed on which 12 controls complete and which eight stop per profile. |
| [Sommerfeld wire system](../compatibility/acceptance/evidence/phase2/ground-kernel.tsv) | 46 wire runs including the 1,066-segment reflector. Maximum relative matrix error below 8.36 × 10⁻¹³ and absolute impedance error below 9.91 × 10⁻¹⁰ Ω. Another 40 controls check printed near fields. |
| [Mixed operator](../compatibility/acceptance/evidence/phase2/mixed.tsv) | 13 historical solves. Largest relative error across four matrix blocks below 3.06 × 10⁻¹³. Largest impedance error below 3.52 × 10⁻¹⁰ Ω. |
| [Incident drive](../compatibility/acceptance/evidence/phase2/incident.tsv) | 23 waves per build. Using the native matrix to isolate the drive, relative errors stayed below 2.51 × 10⁻¹⁶ for the right-hand side and 6.58 × 10⁻¹⁵ for reconstructed currents. |
| [Coupling](../compatibility/acceptance/evidence/phase2/coupling.tsv) | 38 printed pair rows across 16 reports matched. Maximum absolute admittance error below 3.05 × 10⁻¹⁴ S. |
| [RP 1](../compatibility/acceptance/evidence/phase2/ground-wave.tsv) | 190 space-wave and Norton samples. All three magnitudes and phases agreed at printed precision. Maximum relative error in the solved field below 6.40 × 10⁻⁷. |
| [EX 5](../compatibility/acceptance/evidence/phase2/discontinuity.tsv) | 16 starred feed rows matched at printed precision. Maximum relative impedance error below 1.65 × 10⁻¹². |

## Remaining cases

The 13 missing joint passes fall into three groups. A guard means the historical reference would exceed a known limit, use an unsupported input dialect or be unsafe to execute.

| Inventory IDs | Fixed profile | Free profile |
| --- | --- | --- |
| Four large cases, `core/reflector_free`, `core/reflector_soil`, `nbs/yagi_15` and `nbs/yagi_17` | Guarded above 300 segments | Pass |
| Three controls, `core/sloped_90_g1`, `core/sloped_90_g2` and `core/split` | Pass | Guarded for a token exceeding the 20-byte reader buffer |
| Four FUNET files, `auerbach`, `ra10`, `ra20` and `ra20x4` | Guarded because PL is outside the 1981 dialect. The largest also exceeds capacity. | Unsupported plot side files |
| `public/funet-tonna` | Guarded at 361 segments | Unsupported boom connection at an interior wire node |
| `public/guide10` | Unsupported wire rotation and saved numerical Green's function | Same |

The first seven cases already pass their usable profile. The five FUNET examples combine a historical guard and a backend gap. **Guide 10 is the one missing joint pass with both references available.** Expanding the six radials explicitly gives [93.273868 + j18.995401 Ω](screen-ground.md) and reproduces all 78 wire currents and both complex fields at 38 directions in both profiles. The original two-job program still needs `GR` on wires and `WG`/`GF` file reuse. The direct solve earns no credit for that program.

### Known limits outside the inventory

* One [minor-axis normalization probe](normalized-reports.md) failed in both profiles. The reference scale was −186.49 dB. Rounding near a cancellation dominated the normalized value. The original limits and reproducer are preserved.
* Both native table generators raised underflow and denormal flags on one very lossy 0.88 MHz sample. The grids were finite. [Grid evidence](somnec.md) preserves the warning and the maximum error for that sample.
* The dialect determines the `GN 2` magnetic-field convention. A [single ground table](ground-lifetime.md) spans frequency steps and jobs. A later mismatch can stop preflight before any output, while Fortran can print a partial job. A fixed layout models historical storage notices without creating disk factor files.
* A post-solve change of incidence inside an open source group and zero-count `PT 2` sweeps now fail explicitly. A separate review exercised 166 synthetic profile runs. The reader verified 160 supported runs. Six ambiguous or malformed runs stopped before solving. The [regression tests](../tests/test_guide_controls.py) include changes to operator, incidence, normalization and output order.

### What to decide next

Agree on the file contract for saved numerical Green's functions and plot data. Distinguish compatible bytes and side effects from the electrical result after reloading. Test the wire transformations and interior junction separately. For release qualification, freeze the candidate, criteria, build identities, model selection and profile applicability before the first blind run. The [qualification protocol](../compatibility/acceptance/qualification.md) and [offline scorer](../compatibility/acceptance/qualify.py) keep missing outputs and failed comparisons in the selected denominator. The 75 reserved models span 19 related families. A single failure among 75 gives 98.67%. Broader independent public coverage is desirable before a release decision.

## Reproduce

The [backend guide](backend.md) covers installation and example decks. The ordinary backend tests run without historical builds. A full replay also needs the [trusted study archive](../compatibility/reproduce.md), [seeded variants](../compatibility/acceptance/README.md#replaying-the-additional-wire-variants) and verified native and instrumented executables described in the linked experiments. In the original workspace use

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
make test-backend
ANTSOLVE_STUDY="$PWD/.build/recovered-run" make test-backend
make measure-backend measure-variants
make measure-native
make wheel
```

`measure-backend` and `measure-variants` read pinned reference inputs and output. `measure-native` runs verified local diagnostic builds only on trusted controls. All measurements default to `.build/backend-reports`. Set `PY`, `BACKEND_STUDY`, `BACKEND_VARIANTS`, `BACKEND_NATIVE` and `BACKEND_REPORTS` as Make variables for other locations. A wheel build requires the local offline build tools. The wheel check exercises seven decks from the package archive. No reference builds, test models or user files ship in that archive.

The separate historical regression suite `make test-compat` includes a cached source-integrity check when the model archive is present. Use `make test-compat NEC_MODEL_CACHE=` to skip that archive check. The development replay uses neither the reserved decks nor their CSV values.
