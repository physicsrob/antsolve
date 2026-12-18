# NEC-Neo 0.1.0.dev11 verification

**The [offline check](summary.json) found zero regressions against `compatibility-dev6`.** The installed package still runs NEC-2. The [checkout interface](../../../../docs/solver-interface.md) now handles all 35 supported card names on both methods. Historical agreement, feature coverage and physical accuracy each have separate tests.

## Historical comparison

| Public development set | Programs passing all applicable readers | Passing profiles | Comparison with the frozen output after removing timing |
| --- | ---: | ---: | --- |
| [First](../phase3/dev6/first/decision.json) | 104/105 | 185/186 | 185 identical listings, one identical rejection |
| [Second](../phase3/dev6/second/decision.json) | 80/82 | 139/142 | 142 identical listings |
| [Spot check](../phase3/dev6/spot/README.md) | 5/5 | 10/10 | 10 identical listings |

The [procedure](../../check.md) built a fresh wheel and used six workers with one numerical thread each. The smoke suite passed 12/12, the seeded variants 192/192 and the card-order checks 81/81. The joint inventory passed 138/150 with twelve guards. The [three known exceptions](../../check.md#accepted-development-exceptions) on the public sets remain a singular Moxon, a coastal capture and a network terminal impedance. The [independent assessments](../../../../docs/qualification.md) are unchanged. The 99% objective remains open.

The [verification record](verification.json) includes the build hashes, report decisions and indexes from an additional [comparison with dev6](../dev9/README.md#how-we-compared-the-two-builds). The input, exit status, diagnostics and output files also agreed. All 192 per-program records matched after excluding only the candidate listing digest. The passing profile comparisons span 113,382,385 printed fields. The three untimed indexes reproduce their dev10 digests.

## Checkout capabilities

* The [113-case replay](../../../../experiments/solvers/README.md#replay-on-existing-inputs) exercises both formulations with the ordinary execution adapter bypassed for the shared collocation check. NEC-2 reproduces untimed listings and files. Galerkin completes all 113 cases, including the 16 earlier refusals, and all 274 scheduled actions agree with fresh Galerkin solves.
* The [87-program audit](../../../../experiments/solvers/coverage.md) checks the installed path and both checkout paths against the same requested products. The programs include all 39 public reconstructions, arcs, helices, tapered wires, networks, load laws, soil, surfaces, fields, restarts and plot files. All three paths completed all 171 actions on the original intervals. These programs overlap with the replay. Neither set counts toward independent qualification.
* Both methods completed 86/87 [explicit bisections](../../../../experiments/solvers/refinement.csv). The remaining program has two unconnected dipoles crossing in their middle intervals. Bisection would place a new joint at the crossing. Both calculations rejected it and separately accepted a three-way split on the original metal. Mesh selection remains a caller decision.
* The [checkpoint tests](../../../../experiments/solvers/checkpoints.md) verify factor reuse, attachments, inherited controls, invalidation after a kernel change and rejection of incompatible files. Only historical NEC-2 on the original cuts reads and writes native NGF. The experimental methods require matching factors and wire cuts.
* [Independent wire integrals](../../../../experiments/solvers/radii.md), [surface tests](../../../../experiments/solvers/surfaces.md) and [source work checks](../../../../experiments/solvers/discontinuity.md) exercise specific numerical choices. A balanced integral of radiated power can coexist with a large change under refinement. See the [physics log](../../../validation/log.md) for the remaining validation questions.

## Build and test checks

The wheel used package sources from `d46fefe`. A clean clone of `cda1b51` and a rebuild from its source distribution produced byte-identical wheels with Python 3.12.3 and `SOURCE_DATE_EPOCH=1797500769`. The [wheel check](../../../../tests/check_wheel.py) verified 62 package files, two examples and ten antenna decks. A separate installation ran the command-line dipole. Without access to the checkout, the installed reader also restored 60 locally generated runs both before and after rendering, for 120 transfers. Both report layouts and all side files agreed. These transfers used ordinary result records, excluding experimental save objects.

All 550 backend tests passed with the local reference archives. The compatibility target passed 248 tests and four additional scientific checks. The 74 design and 62 mesh tests passed. The installed wheel reproduced nine [design study](../../../../experiments/design/README.md#reproduce-the-study) and 13 [mesh study](../../../../experiments/meshing/README.md#reproduce-the-measurements) files byte for byte, including 150 historical design comparisons. It separately reproduced the [Yagi gradient comparison](../phase3/gradient_check.json).

A clean clone passed 161 shared-solver tests with user warnings treated as errors and replayed the recorded outcomes. The original-cut and refinement audits ran separately. The [Galerkin](../../../../experiments/galerkin/README.md) and [bend studies](../../../../experiments/bends/README.md) passed in the CPU PyTorch environment and the separate SciPy environment for spectral and surface checks. Some test targets overlap.
