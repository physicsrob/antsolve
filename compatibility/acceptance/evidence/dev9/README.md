# NEC-Neo 0.1.0.dev9 verification

**The [full replay](summary.json) found zero regressions against `compatibility-dev6`.** Across the three public sets, all 337 completed listings matched the earlier build after excluding timing lines. The one rejection also matched. The [wire API review](../../../../docs/wire-review.md) covers the changes to physical geometry, subdivision, comparisons and differentiation. The only kernel change gives an existing node contact error a specific exception type. The numerical test and message are unchanged.

| Public development replay | Programs passing all applicable readers | Passing profile comparisons | Outputs matching dev6 |
| --- | ---: | ---: | ---: |
| [First](../phase3/dev6/first/decision.json) | 104/105 | 185/186 | 185 listings and one rejection |
| [Second](../phase3/dev6/second/decision.json) | 80/82 | 139/142 | 142 listings |
| [Spot check](../phase3/dev6/spot/README.md) | 5/5 | 10/10 | 10 listings |

The smoke cases passed 12/12, seeded variants 192/192 and execution sequences 81/81. The inventory has 138/150 joint passes and 288/288 available model and reader pairs. Twelve historical guards remain. The [three public exceptions](../../check.md#accepted-development-exceptions) still cover the singular Moxon, a coastal reference capture and one network terminal impedance. Matching dev6 preserves its known limitations. The [original independent assessments](../../../../docs/qualification.md) are unchanged and the 99% objective remains open.

## How we compared the two builds

We ran [the offline check](../../check.md) with six workers and one numerical thread per worker. It builds one wheel, verifies the pinned inputs and scoring code, then compares the candidate against the retained historical reports. The [verification record](verification.json) gives the package and decision hashes. A profile comparison corresponds to one model and one applicable historical reader.

We also compared the dev9 and dev6 **candidate outputs** directly. For each public program we checked the input bytes, exit status, standard error and external file tree. For listings, we removed only the timing records using [the existing listing hash](../../../fortran/pilot.py). We checked every stored candidate hash against its raw listing where the scorer had one, then compared every model record excluding just that digest. The summary and all other fields agreed exactly. This extra comparison includes programs where a reference capture failed.

To reproduce the untimed index from a [retained replay](../../qualification.md#replay-a-candidate-against-retained-references), use a dictionary keyed by `model/profile` for the candidates. Each entry holds SHA-256 digests named `input.nec`, `status` and `stderr`, the [file tree digest](../../regression.py) under `effects`, and the untimed digest under `listing.out` or null for a rejection. Hash the [sorted JSON encoding](../../reserve.py) of this dictionary. Timing fields can change the original decision digest between runs.

## Wire design and packaging

* The package sources at `9eaf25b` and the source distribution built from `5e71508` produced the same wheel byte for byte. We used Python 3.12.3, setuptools 84.2.1 and `SOURCE_DATE_EPOCH=1797500769`. The [wheel check](../../../../tests/check_wheel.py) covered 62 Python files, the two standalone examples and ten decks. An isolated install ran the [design guide](../../../../docs/design.md) and the console dipole.
* All 549 backend tests passed in a clean clone with the optional reference files. All 74 design tests and 62 meshing tests passed against the isolated installation. The design tests overlap with the backend suite. [Transform checks](../../../../tests/test_design_transforms.py) cover a free-space dipole and a multiband doublet over homogeneous soil.
* The wheel reproduced all nine [geometry study](../../../../experiments/design/README.md#reproduce-the-study) CSVs, including 150 historical comparison rows, and the [earlier derivative check](../phase3/gradient_check.json). The [mesh study](../../../../experiments/meshing/README.md#reproduce-the-measurements) reproduced its twelve numerical and decision files and the derived threshold table. All 22 CSVs matched the checkout byte for byte.
* We repeated the 64 original client calls for the two search studies and all 48 intermediate requests at 2%, 3% and 4%. The live searches chose the recorded counts, used the expected number of trials and produced the expected warnings. For each intermediate request we solved the limiting probe again and recovered its change and frequency using `mesh_change`. These are repeated checks on eight related layouts. They add no votes to the compatibility score.
