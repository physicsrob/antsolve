# NEC-Neo 0.1.0.dev12 verification

The last development wheel before the two solvers shipped together reproduced [every recorded decision](summary.json) from `compatibility-dev6`. At this revision NEC-2 ran from the wheel. The separate solver interface and Galerkin method still ran from the checkout.

## Historical comparison

The [offline check](../../check.md) used the same inputs, reference archives, reader and tolerances. It built one wheel from `5feb588` and used six workers with one numerical thread each.

| Development set | Programs | Passing profiles | Compared with dev6, ignoring report timings |
| --- | ---: | ---: | --- |
| First | 104/105 | 185/186 | 185 identical listings and one identical rejection |
| Second | 80/82 | 139/142 | 142 identical listings |
| Spot | 5/5 | 10/10 | 10 identical listings |

The [verification record](verification.json) records build hashes, results, and the indexes for [comparisons with dev6](../dev9/README.md#how-we-compared-the-two-builds). Exit status, diagnostics, input and external files agreed. The 192 program records matched apart from the candidate listing digest. The passing reports span 113,382,385 printed numerical fields. Smoke passed 12/12, generated variants 192/192 and inventory 138/150 with twelve guards. All 81 sequence checks passed.

The singular Moxon job, failed coastal capture and network terminal with tiny current remain [exceptions](../../check.md#accepted-development-exceptions). These development results leave the [independent objective](../../../../docs/qualification.md) open.

## Review of the two methods

The [architecture review](../../../../docs/solver-architecture-review.md) covers the shared job schedule, circuit loads, storage of numerical factors, gradients and extension of saved systems. The [comparison with dev11](comparison.json) covers 776 solver and program combinations including the [113-case replay](../../../../experiments/solvers/README.md#replay-on-existing-inputs), [87-program audit](../../../../experiments/solvers/coverage.md) and refinement runs. The sets overlap.

All 487 completed NEC-2 comparisons retained their unrounded arrays, untimed reports and files. Both formulations still rejected bisection of the unjoined crossed dipoles and accepted thirds. Galerkin changed the evaluation of reciprocal interactions and the handling of newly split integration panels. Its largest port change was 0.002793 Ω on the monopole and screen restart in manual example 10. Recreate previous experimental Galerkin saves with `WG` before continuing with `GF`. Native NEC-2 factors are unchanged.

The [loaded dipole study](study.json) records two searches and a cross-check with both methods on unused cuts. These are numerical consistency checks. They cannot resolve the remaining questions about physical accuracy.

## Build and test checks

The clean clone at `df1dce4` and its source archive both yielded the same 62-module wheel as the historical comparison with Python 3.12.3 and `SOURCE_DATE_EPOCH=1797500769`. The isolated wheel ran both package examples and ten antenna decks. It read 60 local result records before and after rendering, for 120 transfers without the checkout. A second test used just the 17 required solver and package files from the research tree on top of the wheel to check selection, loads, subdivision and derivatives.

* The backend passed 557 tests with native archives. The compatibility target passed 248 checks plus four more with SciPy.
* All 193 solver tests passed with PyTorch user warnings treated as errors. The recorded replay and both capability audits reproduced their decisions.
* The 74 design and 62 mesh tests passed. The installed wheel reproduced nine design study CSVs, 13 mesh study CSVs and the Yagi gradient comparison.
* The Galerkin target ran 59 cases with five skips, then nine checks in the separate SciPy environment. The bend studies passed seven PyTorch and 69 SciPy cases.

Some tests and inputs appear in several targets. Their counts should stay separate.
