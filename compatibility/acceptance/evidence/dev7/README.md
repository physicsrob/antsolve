# Checking dev7 against dev6

**The [completed check](summary.json) found zero regressions.** The [verification record](verification.json) identifies the wheel, source commits, tests and independent output comparisons. The uninterrupted run took 16 minutes 44 seconds with four workers on this shared host. A previous run stopped during the spot check and produced no summary. We restarted the entire check. To check a change, run [`make check-compatibility`](../../check.md) with the local reference archive.

| Public set | Programs passing all applicable profiles | Passing profile comparisons | Output compared with dev6 |
| --- | ---: | ---: | --- |
| [First](../phase3/dev6/first/decision.json) | 104/105 | 185/186 | 185 identical listings excluding timing and one identical rejection |
| [Second](../phase3/dev6/second/decision.json) | 80/82 | 139/142 | 142 identical listings excluding timing |
| [Spot check](../phase3/dev6/spot/README.md) | 5/5 | 10/10 | 10 identical listings excluding timing |

One model can have two profiles. In the second set the coastal program had two unsuccessful reference captures and the network terminal exceeded its numerical tolerance in one profile. All three candidate listings reproduced dev6. Those comparisons still fail against the historical references. The [accepted exceptions](../../check.md#accepted-development-exceptions) also include the singular Moxon in the first set. Keep separate denominators and retain both [original independent decisions](../../../../docs/qualification.md).

## What was verified

* The command built a wheel from the working tree and used it throughout the run. An offline rebuild from the source distribution produced the same bytes. The [packaged example](../../../../docs/package.md) ran in an empty directory.
* Every public program retained its applicable profiles, decision, discrepancy records and reference digests. An additional audit read the temporary candidate files during the run and compared input, status, standard error, side files and [untimed listings](../../../fortran/pilot.py) against the archived dev6 wheel outputs. The [dev6 comparison procedure](../phase3/dev6/README.md#comparing-builds) defines the aggregate hashes. Only the ordinary engineering rules and named exceptions govern future changes.
* The [inventory](../phase3/inventory/summary.tsv), [smoke](../phase3/smoke/summary.tsv) and [variant](../phase3/variants/summary.tsv) comparisons reproduced all nine TSV files. This includes 288 available inventory comparisons. The twelve missing comparisons keep the joint score at 138/150. The separate controls checked all twelve candidate behaviors and 81 execution sequences.
* In a clean clone, `make test test-probe test-formats test-compat` ran 819 tests with no skips. The measurement targets reproduced all 14 [native reports](../phase3/native/) byte for byte. With an isolated wheel and no private data, 457 backend tests passed and 34 were skipped. Those 34 require archived inputs or native tools and passed in the full run.
* The installed wheel reproduced the [optimization results](../phase3/gradient_check.json), including the 1981 check at both geometries. The [architecture review](../../../../docs/architecture-review.md#decisions-after-the-dev6-freeze) discusses the [step timings](timing.json) and [peak memory](peak.jsonl).

## Checks that should fail

We used disposable copies for two deliberate failures. Replacing one bad report with its matching reference and truncating a different good report left the total at one pass out of two. The checker named both the improvement and the regression. A modified wheel that truncated the straight dipole’s free-field listing scored 4/5 on the spot set, identified `spot-3fee54348103adda/free` and returned a failure status. A missing reference archive also stopped the command before the build. The [automated checks](../../../../tests/test_compatibility_check.py) cover the corresponding decisions and failure conditions.
