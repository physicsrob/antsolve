# Phase 3 compatibility and design review

**The development backend runs all ten manual examples in both historical profiles.** The original [example 10](../compatibility/models/free/guide10.nec) saves a radial screen and reuses it for a vertical antenna. The full two-job program, the separate-file restart and the [direct control](screen-ground.md) agree on a feed impedance of approximately 93.274 + j18.995 Ω.

See the [backend guide](backend.md) to run the examples, the [architecture review](architecture-review.md) for the design decisions and the [public assessments](qualification.md) for independent results and later replays. This phase implements historical conventions. Proposed corrections stay in the [research log](../compatibility/validation/log.md).

## Public workloads

The [independent assessments](qualification.md) passed 41/105 and 66/82 public programs. Replaying `0.1.0.dev6` on the same inputs gave 104/105 and 80/82 with the reviewed readers. These later scores include fixes made after studying the failures. A singular transmission line, a ground-generator warning and a terminal with current near 10⁻¹⁵ A remain failures. Keep development and independent evidence separate and defer new physics.

## Development evidence

A pass requires behavior, engineering agreement and report layout together, plus any required file effects. Each model earns one joint vote only when both historical profiles pass in the inventory. The [independent selection](../compatibility/acceptance/catalog.md) uses its own predeclared profile applicability rules.

| Development set | January 1981 fixed | NEC2DX free | Both profiles | Earlier joint result |
| --- | ---: | ---: | ---: | ---: |
| [Inventory](../compatibility/acceptance/evidence/phase3/inventory/scorecard.tsv) | 141/150 | 147/150 | **138/150** | 137/150 |
| [Public subset](../compatibility/acceptance/evidence/phase3/inventory/summary.tsv) | 34/39 | 39/39 | **34/39** | 33/39 |
| [Smoke](../compatibility/acceptance/evidence/phase3/smoke/scorecard.tsv) | 12/12 | 12/12 | **12/12** | 12/12 |
| [Seeded wire variants](../compatibility/acceptance/evidence/phase3/variants/scorecard.tsv) | 192/192 | 192/192 | **192/192** | 192/192 |

The inventory includes 288 runnable pairs, all passing. The full joint score remains 92%. Six fixed programs exceed 300 segments, including one that also requests `PL`. Three more require `PL`, which is absent from the fixed grammar. Three free programs contain tokens longer than the reference buffer. Keep the guarded pairs in view. A missing historical result supplies no numerical evidence.

| Guard | Models |
| --- | --- |
| Fixed capacity only | Two 1,066-segment reflectors, NBS Yagis 15 and 17, and the 361-segment Tonna |
| Free-only `PL` request | Four FUNET arrays, including the 552-segment RA20×4 that also exceeds fixed capacity |
| Free token length | Two sloped wire cases and the split dipole |

The [installed wheel diagnostic](../compatibility/acceptance/evidence/phase3/guarded.tsv) exercised those twelve inputs separately without launching either native reader. Eight produced complete reports and finite currents and fields, including both 1,066-segment reflectors. Four stopped with `Unsupported` at the first `PL` in a fixed-column job. The same four models pass in the applicable free-field profile. The [candidate-only checks](../compatibility/acceptance/evidence/phase3/dev6/backend_replay.py) run with `make measure-backend`. None of the twelve additional results earns a reference comparison.

The [Tonna report](wire-geometry.md) now matches on all 13,038 numerical cells including the feed at absolute segment 15. All 81 [sequence controls](../compatibility/acceptance/evidence/phase3/dev6/backend_replay.py) also passed. Suites overlap and include synthetic cases. Do not pool these counts with the independent evaluation.

Of 3,660,142 decoded values in passing fixed inventory reports, 13,565 changed at print precision. The free reports had 15,100 changes in 3,831,927 values. This includes 5,311 and 6,460 switches at the printed gain floor. The [measurements](../compatibility/acceptance/evidence/phase3/inventory/observables.tsv) cover every aligned row and both complex field components at nulls. The [criteria](../compatibility/acceptance/criteria.md) keep engineering tolerances separate from precision diagnostics.

## Historical controls

| Area | Result |
| --- | --- |
| [Native saved systems](../compatibility/acceptance/evidence/phase3/native/interop.tsv) | 24 cross-reads using both original programs and both file producers. The largest relative operator discrepancy was below 1.87 × 10⁻¹². All 24,572 decoded fields passed. |
| [Saved-system continuations](../compatibility/acceptance/evidence/phase3/native/green.tsv) | 67 pairs with reference and reserialized files, including frozen loads, new junctions and patch attachment. This includes the 24 native examples above. |
| [Restart conventions](../compatibility/acceptance/evidence/phase3/native/green-restart.tsv) | Twelve checks and 3,104 identical printed fields. Carry the image connection through a restart by repeating `GE 1`. See [known traps](ngf.md#restart-behavior). |
| [Plots](../compatibility/acceptance/evidence/phase3/native/plots.tsv) | 1,808 plot rows from four published arrays and 68 synthetic controls. Seven [additional controls](plots.md) include zero-byte files and average-only patterns. |
| [Tapers, arcs, loops and helices](../compatibility/acceptance/evidence/phase3/native/wire-shapes.tsv) | 43 native runs with 20,610 equal printed fields. The older grammar lacks `GH`. |
| [Wire transforms, interior junctions and terrain](../compatibility/acceptance/evidence/phase3/native/wire-controls.txt) | Both programs passed the same 51 controls. Three near-null print differences per profile among 21,759 fields. See the [examples](terrain.md). |
| [Network pivots](network-pivots.md) | All 12 synthetic comparisons, including asymmetry controls, passed. The [reader policy](../compatibility/acceptance/diagnostic-policy.md) identifies the additional numerical diagnostic. |
| [Near fields at the axis](near-axis.md) | Both readers passed the same twelve controls with 3,475 matching printed values each. |
| [Additional card controls](cards.md) | Fourteen comparisons on `EK`, 36 on [loading](load-fields.md), 40 on [voltage sources](excitation-fields.md), 30 on [pattern switches and termination](../tests/test_report_options.py), 26 on [impedance summaries](single-frequency-ex.md) and 16 on [signed power](signed-power.md). |
| [Other controls](../tests/test_listing_controls.py) | Geometry without a solve, empty and spherical near-field grids, normalized and average-only patterns, and ordinary source options. |
| [Retained measurements](../compatibility/acceptance/evidence/phase3/native/) | Native grid generation, lifetime, operators, incident fields, networks, coupling, ground wave and discontinuity checks were repeated. See [Phase 2](phase2.md) for their scope. |

## Reproduction

Run from the project root with Python and the [trusted local archives](../compatibility/reproduce.md) available. Set `PY` to the environment's interpreter if necessary.

```sh
make test-backend
make wheel
make measure-backend measure-variants
make measure-native
python -m compatibility.stream_check
```

`measure-backend` and `measure-variants` compare with previously recorded outputs and check the earlier baselines. `measure-native` runs the pinned local binaries on bounded controls. It never selects an arbitrary deck. Set `BACKEND_STUDY`, `BACKEND_VARIANTS`, `BACKEND_NATIVE` and `BACKEND_REPORTS` to change paths. The [independent assessment](../compatibility/acceptance/qualification.md) has a dedicated registration, capture and scoring process.
