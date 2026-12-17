# Development replay of both public assessments

The [first](../qualification/freeze.md) and [second](../fresh/freeze.md) registrations identify the original workloads. The [assessment report](../../../../../docs/qualification.md) preserves the first observations separately. Both workloads were known to the team when making this build. They are regression tests.

## Candidate

* Source and reviewed reader at `1acd5c01504068e00949c2a1b02f673b2bb6fdf6`
* `SOURCE_DATE_EPOCH=1797500769`, Python 3.12.3, setuptools 84.2.1 and single-threaded PyTorch 2.13.0+cpu with NumPy 2.5.5
* `nec_neo-0.1.0.dev6-py3-none-any.whl` with SHA-256 `219231bbd23aa988e5475c6994cb9e10bd1e4ef866f7f96d41ad98abed2c4931`

The wheel built from the source distribution matched a direct build byte for byte. The [first](first/regression.json) and [second](second/regression.json) replay records give the input and reference index hashes. Each historical capture was reused without modification, including diagnostics and capture errors. The [regression driver](../../../regression.py) replaces only the candidate digest in the selection. Each candidate pair runs in its own process.

| Program set | Registered inputs | New selection SHA-256 | Local archive under `.build/` |
| --- | --- | --- | --- |
| First | [105 programs](first/selection.json) | `4a6830e3742efbec202ebc75f59edbb00e810229d6b906d77608423938716259` | `phase3-regression-dev6` |
| Second | [82 programs](second/selection.json) | `cc714720d5176d0d10d2865da60627807ba62c58d1ce9b7835b1d15a5c3294cb` | `phase3-fresh-regression-dev6` |

Use the [replay procedure](../../../qualification.md#replay-a-candidate-against-retained-references) with the matching original selection, staged inputs and retained native index. Review the resulting archive offline with the reader from the original assessment and the reader above. A below-threshold score returns status 1 after producing its decision. These decisions preserve the printed text hashes, disagreements, family summaries and vote for each program. They cannot reconstruct the original inputs and listings.

## Comparing builds

For each paired capture compare exact input bytes, status, standard error and all external products. Compare the output with [only the timing records removed](../../../../fortran/pilot.py). Hash the sorted mapping from `model/profile` to those digests, using the same [encoding](../../../reserve.py) and [file tree digest](../../../regression.py) as the reference index.

The [intermediate wheel](dev5-parity.json) had already reproduced all 185 successful untimed listings and one rejection on the first set with the same result as the [earlier development wheel](../regression/README.md). The deployment checks remain separate from historical agreement.

| Selection | Scored by the original reader | Scored by the reviewed reader | [Comparison method](../../../qualification.md#replay-a-candidate-against-retained-references) |
| --- | ---: | ---: | --- |
| First | [102/105](first/frozen-reader.json) | [104/105](first/decision.json) | [185 unchanged reports, one unchanged rejection](first/parity.json) compared with `dev4` |
| Second | [78/82](second/frozen-reader.json) | [80/82](second/decision.json) | [121 unchanged reports, 21 new reports](second/parity.json) compared with `dev5` |

The [first remaining failure](first/failures.tsv) and [second set of failures](second/failures.tsv) stay in the decisions. The extra coastal comparison in the second receipt used separate reference outputs from the [development study](../../../../../docs/coastal-reference.md). It never affected the assessment or replay score.

Run `python -m unittest tests.test_qualification_evidence` from a checkout to verify both input plans, candidate changes, original decisions and replay counts without a network or native compiler. The private archives are required to recheck each raw digest.
