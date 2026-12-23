# NEC-Neo 0.1.0.dev10 verification

**The [offline replay](summary.json) found zero regressions against `compatibility-dev6`.** This release shares the [deck scheduler](../../../../antsolve/backend.py), physical measurements and result types with the [two-solver experiment](../../../../docs/solver-interface.md). The installed APIs continue to use NEC-2. The checkout supplies the method selector, Galerkin calculations and experimental component and ground adapters.

## Historical behavior

| Public development set | Programs passing all applicable readers | Passing profile comparisons | Candidate output identical to dev6 after excluding timing |
| --- | ---: | ---: | --- |
| [First](../phase3/dev6/first/decision.json) | 104/105 | 185/186 | 185 listings and one rejection |
| [Second](../phase3/dev6/second/decision.json) | 80/82 | 139/142 | 142 listings |
| [Spot check](../phase3/dev6/spot/README.md) | 5/5 | 10/10 | 10 listings |

The smoke suite passed 12/12, the seeded variants 192/192 and the card-order probes 81/81. The joint inventory passed 138/150 with 12 historical guards. The [accepted exceptions](../../check.md#accepted-development-exceptions) remain a singular Moxon, a coastal reference capture and a network terminal impedance. These are replays of development data. The [independent qualification results](../../../../docs/qualification.md) remain unchanged and the 99% objective is still open.

We ran [the offline check](../../check.md) with six workers and one numerical thread per worker. The historical references and scoring rules passed their pinned checks. The [verification record](verification.json) captures the wheel, source archive, per-set decisions and output digests. We additionally compared the candidate outputs with the preserved dev6 outputs using the [dev9 procedure](../dev9/README.md#how-we-compared-the-two-builds). All 337 completed listings and the single rejection agreed, including input bytes, status, diagnostics and file effects. The three untimed indexes reproduce their dev9 digests exactly. All 192 individual model records agree with dev6 after excluding just the candidate listing digest. The passing profiles compare 113,382,385 printed fields.

## What else we tested

* The candidate wheel used package sources from `26e2fc7`. Building from a clean clone of `0828ff5` and from its source distribution gave byte-identical wheels with Python 3.12.3 and `SOURCE_DATE_EPOCH=1797500769`. The [wheel check](../../../../tests/check_wheel.py) verified 62 Python files, two standalone examples and ten decks. An isolated install ran the console dipole. It also restored 12 locally generated checkout runs with lazy and rendered reports, both listing layouts and plot files while the experimental modules were unavailable.
* All 550 backend tests passed with the optional local reference files. The wheel also passed the 74 design and 62 mesh tests. Some tests overlap. It reproduced all nine [design study](../../../../experiments/design/README.md#reproduce-the-study) and 13 [mesh study](../../../../experiments/meshing/README.md#reproduce-the-measurements) CSV files byte for byte, including 150 historical design rows, plus the [Yagi gradient check](../phase3/gradient_check.json).
* All 75 shared-solver tests and the [recorded replay](../../../../experiments/solvers/README.md#replay-on-existing-inputs) passed. With the ordinary execution adapter bypassed, shared wire collocation reproduced the installed untimed listings and file maps in 113/113 cases. Galerkin handled 97/113. The 231 scheduled Galerkin actions matched fresh solves of the same method. Its 16 explicit refusals cover `GN 2` and active kernel controls. The separate [EK and KH probes](../../../../experiments/solvers/controls.md) passed 28/28 comparisons with the two local Fortran builds.
* All 64 original mesh search requests reproduced their recorded selections, number of trials and warnings. The [Galerkin study](../../../../experiments/galerkin/README.md) passed with its spectral checks in the separate SciPy environment. The [bend and junction tests](../../../../experiments/bends/README.md) passed in both numerical environments.
* Conservation, loading, boundary fields and port reciprocity are [separate physical checks](../../../validation/log.md#do-correct-load-measurements-imply-a-correct-power-balance). Neither the listing comparisons nor the number of supported commands proves that a formulation is more accurate.
