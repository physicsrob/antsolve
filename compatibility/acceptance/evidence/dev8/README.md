# NEC-Neo 0.1.0.dev8 compatibility verification

**The [full replay](summary.json) found zero regressions against `compatibility-dev6`.** The new [physical wire API](../../../../docs/design.md) is a separate entry point. Every previously existing Python file in `necneo` is unchanged from `b12f3a2`. The [verification record](verification.json) identifies the package sources, artifact hashes, profile counts and decisions.

## Historical program checks

We ran [`make check-compatibility`](../../check.md) with six workers and one numerical thread per worker. The same wheel provided all simulations. The reference files and comparison rules were checked against their existing locks. Smoke passed 12/12 and seeded variants 192/192. The inventory retained 138/150 joint passes, 288/288 available model and reader pairs, and 12 historical guards. The execution-order check also passed all 81 sequences.

| Public development replay | Programs passing all applicable readers | Passing profile comparisons |
| --- | ---: | ---: |
| [First](../phase3/dev6/first/decision.json) | 104/105 | 185/186 |
| [Second](../phase3/dev6/second/decision.json) | 80/82 | 139/142 |
| [Spot check](../phase3/dev6/spot/README.md) | 5/5 | 10/10 |

The summaries and per-model decision records matched dev6 after excluding the candidate file digest field from each profile. The three [known exceptions](../../check.md#accepted-development-exceptions) remain. The singular Moxon and coastal program have historical reference issues. The network terminal impedance remains outside tolerance in one profile. Twelve guarded inventory cases remain separately recorded. The [original independent qualification results](../../../../docs/qualification.md) still apply. The 99% objective is open.

## Distribution and wire design checks

* We built the dev8 wheel from the package at `00c8cf9` using setuptools, Python 3.12.3 and `SOURCE_DATE_EPOCH=1797500769`. The [wheel check](../../../../tests/check_wheel.py) verified 62 Python files, two standalone examples, ten decks and the NumPy and PyTorch dependencies. An isolated installation also ran every example in the design guide. An offline rebuild from the dev8 source distribution reproduced the checked wheel byte for byte.
* The [wire API tests](../../../../tests/test_design_api.py) align the actual drive spans on the dipole and Yagi, compare oriented center currents, impedance and accepted power, then check both complex field components and linear gain over each deck's full 3,660 directions.
* The checked wheel reproduced all nine [geometry study](../../../../experiments/design/README.md#reproduce-the-study) CSVs byte for byte, including 150 historical replay rows. The earlier [Yagi derivative and geometry check](../phase3/gradient_check.json) also reproduced exactly with the 1981 reference. The same wheel reproduced all twelve [mesh study](../../../../experiments/meshing/README.md#reproduce-the-measurements) CSVs in the recorded environment.
* The 542 tests in `make test-backend` passed with the local reference archives enabled. `make test-design` and `make test-meshing` include separate numerical and research checks. These test collections overlap. The mesh decisions and physical power residuals have no effect on historical program scoring.
