# Checking a change against Antsolve dev6

From the workspace root or a local worktree, run

```sh
make check-compatibility
```

**Success means no previously passing comparison was lost and every recorded exception stayed within its documented bounds.** An improved result cannot offset a regression elsewhere. A successful check leaves the historical [qualification decisions](../../docs/qualification.md) intact. It establishes neither a general pass rate nor physical accuracy.

The command builds the current working files in a clean directory and checks the wheel contents. Uncommitted changes to `antsolve` count. An old wheel in `dist/` cannot substitute for them. One wheel supplies the in-memory calls, CLI executions and standalone package example. The scorer uses retained historical reports. It never launches Fortran or downloads a model.

The [0.1.0rc2 verification](evidence/rc2/README.md) covers the new default and the explicit compatibility selection. The [0.1.0rc1 verification](evidence/rc1/README.md) covers the wheel with both solvers, the two public APIs and the direct NEC2DX comparisons for the Yagis, vertical and dipole.

The [dev12 verification](evidence/dev12/README.md) covers the two-solver architecture review, including circuit reuse, file handling and the physical design API. The [dev11 verification](evidence/dev11/README.md) covers the expanded checkout interface and its shared backend changes. The [dev10 verification](evidence/dev10/README.md) checks the common scheduler, writer, result types and physical measurements. The [dev9 verification](evidence/dev9/README.md) covers explicit subdivision, mesh comparisons and differentiation. The [dev8 verification](evidence/dev8/README.md) records the first installed wire API and [completed comparison](evidence/dev8/summary.json). The [dev7 verification](evidence/dev7/README.md) also covers deliberate failures used to test the comparison logic.

## Selecting compatibility mode

The historical check calls `antsolve.compat.simulate` and passes `--compat`
to the candidate CLI. The [adapter](mode.py) supplies the current package
name to the frozen launcher and to the [archived Python controls](evidence/phase3/dev6/backend_replay.py).
Both programs still match their original dev6 hashes. The [scorer](outcomes.py)
expects the new executable name at the start of the singular-line diagnostic
and checks the rest of the message verbatim.

The [check](check.py) also selects NEC-2 for scorecard evaluation. The reference
executables, decks, captured evidence and numerical tolerances are unchanged.
Separate [tests](../../tests/test_solver_modes.py) verify that ordinary calls
use the default solver and that neither solver accepts the other’s factors.

## What runs

| Workload | dev6 result | Comparison |
| --- | ---: | --- |
| [Smoke](evidence/phase3/smoke/summary.tsv) | 12/12 | Fixed and free reports, including sweep order |
| [Inventory](evidence/phase3/inventory/summary.tsv) | 138/150 | Every one of 288 available profile comparisons, including saved and plot files |
| [Wire variants](evidence/phase3/variants/summary.tsv) | 192/192 | Both input profiles |
| [Execution order](evidence/phase3/dev6/backend_replay.py) | 81/81 | NEC2DX control sequences |
| [First public set](evidence/phase3/dev6/first/decision.json) | 104/105 | 186 applicable pairs |
| [Second public set](evidence/phase3/dev6/second/decision.json) | 80/82 | 142 applicable pairs |
| [Spot check](evidence/phase3/dev6/spot/README.md) | 5/5 | 10 applicable pairs |

These sets differ in purpose and some overlap. Keep them separate. The public replay preserves the original inputs, applicable profiles, reference indices and output requirements. Only the candidate digest changes. Each pair runs through the [isolated CLI replay](regression.py). Each program requires all its applicable profiles to pass.

The [baseline](evidence/phase3/dev6/baseline.sha256) and [supplementary hashes](evidence/phase3/dev6/check.sha256) protect the rules, readers, historical decisions and controls. The supplementary list includes the spot results recorded after the tag. No original executable is needed for a replay. Elapsed time and the candidate's exact last digits can change under the frozen [comparison rules](criteria.md).

## Accepted development exceptions

The following cases stay in their original denominators as failures. The [regression comparison](outcomes.py) limits the exception to the named input, profile and behavior. A different rejection, missing candidate, new discrepancy or loss of a formerly passing profile fails the check.

| Public input | Accepted behavior | What the check still requires |
| --- | --- | --- |
| [Coincident Moxon copies](evidence/phase3/dev6/first/failures.tsv), `xnec2c-71f582bacaccfa0f`, free | A zero-length transmission line leads to nonfinite Fortran output. | Preserve the specific dev6 rejection, nonzero status and absence of report or side files. |
| [Coastal ground](../../docs/coastal-reference.md), `fresh-9d773292e6918f6e`, both profiles | Diagnostics from both SOMNEC generators blocked the original references. | Each new candidate must complete and agree with the independent, pinned coastal control. This diagnostic earns no extra vote. |
| [Network terminal](evidence/phase3/dev6/second/failures.tsv), `fresh-8b95a9302c2f85e5`, free | A current near 10⁻¹⁵ A amplifies the impedance discrepancy at one terminal. | Require a pass or at most the single original violation at the same row, same limit, no greater error and no other failed layer. |

The [twelve guarded inventory pairs](evidence/phase3/guarded.tsv) lack a safe historical comparison. Five exceed fixed storage alone, four need free-only `PL` (one also exceeds storage), and three exceed NEC2DX's token buffer. Keep testing the candidate separately. Eight must solve with the recorded structure, feed and sample counts and finite results. Four must report unsupported fixed-column `PL`. Their other profiles remain fully checked.

## Running elsewhere

Use Linux with `prlimit`, Make, setuptools 77.0.3 or newer and the package dependencies. The original workspace already contains the reference archive. For a separate checkout, point to the same private cache and Python environment, for example

```sh
make check-compatibility PY=/path/to/venv/bin/python COMPAT_CACHE=/path/to/original/.build
```

The cache includes the [historical replay](../reproduce.md) in `recovered-run/`, [variants](README.md#replaying-the-additional-wire-variants) in `variants/`, and `phase3-coastal-study/`. The three public archives use `phase3-qualification/`, `phase3-fresh-qualification/` and `dev6-freeze/`. Each needs `stage/`, `run/run.json` and the reference directories under `run/captures/`. The raw material stays outside Git. A missing or changed reference cannot produce a successful check. Without the private archive, `make test-backend` still runs the offline product tests.

The default is four workers, each with one numerical thread. Set `COMPAT_JOBS=1` for a smaller machine. Each invocation prints its own directory under `.build/check-compatibility/`. Check `summary.json` for the wheel digest, regressions, improvements and known exceptions. Development suites retain TSV scorecards. Public sets retain the decisions, settings and progress logs. A public regression also retains its paired reports in `failed-replay/`. Successful temporary captures are discarded. An interrupted or incomplete run has no final summary.

A public set’s `progress.log` counts completed candidate runs. The reader then scores the full reports, which can take several minutes even after the last pair appears in the log. The first public set alone has more than 80 million printed values. Allow space for temporary inputs, references and new reports. This set used about 1.6 GiB locally.

The [automated tests](../../tests/test_compatibility_check.py) exercise equal totals with changed identities, incomplete coverage, altered rules, a wheel swap and failure modes hidden by reference diagnostics. The command returns nonzero for regressions and for incomplete checks. Investigate the affected model and profile before accepting a change to the baseline.
