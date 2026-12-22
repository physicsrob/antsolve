# Development scorecard for NEC-2 listings

Compare the backend with historical Fortran on exactly the same input bytes. A model passes only if **behavior, numerical results and printed layout** all pass on the same listing. The [provisional criteria](criteria.md) were set before the first package replay. These examples are for development. They cannot establish the [99% release target](../../ROADMAP.md#how-to-measure-99).

See [Phase 3](../../docs/phase3.md) for the current [inventory](evidence/phase3/inventory/summary.tsv), [smoke](evidence/phase3/smoke/summary.tsv), [variant](evidence/phase3/variants/summary.tsv) and [native](evidence/phase3/native/) results. The earlier [Phase 1](../../docs/phase1.md) and [Phase 2](../../docs/phase2.md) baselines remain available. The [qualification protocol](qualification.md) governs independent public models. The [first decision](evidence/phase3/qualification/decision.json) and [second decision](evidence/phase3/fresh/decision.json) remain separate from [regression runs](evidence/phase3/dev6/README.md). See the [interpretation by program and profile](../../docs/qualification.md).

The [second release candidate verification](evidence/rc2/README.md) includes the frozen comparison, the 14-element Yagi and the installed package. The [physical validation](../../experiments/solvers/default/README.md) checks Antsolve separately.

## Run

For a complete regression check against dev6, use [`make check-compatibility`](check.md). It covers the development suites below, sequence and guarded-input controls, and the three public replays. It requires the local reference archive.

Use the project environment and a completed [historical replay](../reproduce.md). From a worktree under `.worktrees/`, the local commands are

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=../../.venv/bin/python
STUDY=../../.build/recovered-run
"$PY" -m compatibility.acceptance --study "$STUDY" --suite smoke --output .build/smoke
"$PY" -m compatibility.acceptance --study "$STUDY" --suite public --output .build/public-check
"$PY" -m compatibility.acceptance --study "$STUDY" --output .build/inventory
"$PY" -m compatibility.acceptance --study "$STUDY" --profile fixed \
  --case core/half --case guide/example1 --case network/direct \
  --output .build/selected --require-all
```

The command calls `antsolve.compat.simulate` once per selected profile and model with a verified reference. It never executes Fortran, substitutes native output for the candidate or opens the reserved examples. The default profile is `both`. Choose `fixed` for the January 1981 reconstruction (`fixed-bz`, `nec1981`) or `free` for NEC2DX (`free`, `nec2d`). Repeat `--case` to select models. A bare `crossed` includes both `core/crossed` and `network/crossed`.

| Suite | Model IDs per profile | Purpose |
| --- | ---: | --- |
| `inventory` (default) | 150 | 111 diagnostics and all 39 public examples. Keep the 19 control programs and multiple variants of the same design visible. |
| `public` | 39 | The [published and off-the-shelf regressions](../models/README.md), grouped by antenna family or job type. Includes difficult external-file, surface and scattering cases. |
| `smoke` | 12 | The [exact shareable kit](../smoke/README.md), including three sweeps whose deck bytes differ from the similarly named inventory programs. |
| `variants` | 192 | [Seeded variations](../../docs/numerics.md#additional-wire-variants) of 12 familiar wire families. Pass their separate directory to `--study`. |

Do not add the suite totals. Smoke and inventory overlap, and public is a subset of inventory. Diagnostics use their original study groups. The public families in [inventory.py](inventory.py) are reporting categories, with multi-job files counted once. The inventory overrepresents some families and boundary cases.

## Replaying the additional wire variants

The `variants` suite reads ordinary reports saved alongside the [fixed](evidence/nec.tsv) and [free](evidence/nec2dx.tsv) diagnostic measurements. The original workspace already has these input and report pairs in `.build/variants`. To regenerate them elsewhere, start from the root of a checkout with the [four verified builds](../../docs/numerics.md#additional-wire-variants). Choose a fresh `--save` directory. The default `--build` expects `.build/printed` and `.build/reference`. The commands below assume the diagnostic builds are under the replay directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for program in nec nec2dx
do
  .venv/bin/python -m tests.test_kernels_variants --program "$program" \
    --runs .build/recovered-run --save .build/variants > ".build/$program.tsv"
done
make measure-variants
```

The generated decks and ordinary listings must match the checked-in hashes before any comparison. These saved copies contain two files per case. The generation step checks the original exit status and stderr. The two input encodings use different rounding and require separate native controls.

## Read the scorecard

The output directory receives three TSV files, replacing any previous files with those names.

* `scorecard.tsv` records one row per model and profile with the three decisions, external file checks, status, notes, exact changed-cell count, gain-floor transitions and fingerprints. Empty decisions mean unverified. Exact counts compare decoded values where the identities align. The untimed hashes also expose spelling and signed zero.
* `summary.tsv` gives model counts by profile, cohort and family. The `joint` rows count each ID once and require both profiles to pass. A joint ID may have different failures across profiles, so failure columns can overlap. The `passed` count always uses all three layers together. The denominator is `models`, including every guard, unsupported case, missing reference, failure and unverified listing.
* `observables.tsv` records each observable's worst error relative to its allowed limit, the absolute error and limit in the observable's units, the location and the number of violations. The reported row uses one-based numbering within the section. A layout failure can still yield useful numbers. Misaligned sections, ports or observation grids prevent numerical scoring.

A normal run exits nonzero on missing or stale evidence and unexpected errors. Other failures remain visible in the scorecard and totals. Use `--check-baseline` to fail if any previously passing profile and model in any earlier baseline now fails, even if another improvement leaves the total unchanged. It verifies the input and reference hashes, and allows different candidate hashes within the specified limits. The public subset uses the inventory baseline. Use `--require-all` to exit nonzero for **any** non-passing case. Regression tests run independently of the recovered replay with `python -m unittest tests.test_acceptance tests.test_acceptance_scorecard`.

For a single pair, use `from compatibility.acceptance import compare` and `score = compare(reference_text, candidate_text)`. Inspect `score.passed`, `score.note` and `score.worst`. The default [surface and excitation reader](../surface_reports.py) extends the independent [wire](../reports.py) and [network](../network_reports.py) readers. An optional `reader=` callback must decode both listings to the same report type. For an injected backend, call `scorecard.evaluate(case, study_path, simulate, unsupported=Unsupported)` for each case from `inventory.fixtures()`.

## Evidence and limits

The [fixed inventory](../printed_candidate/results.tsv), [NEC2DX study](../evidence/study/comparison.csv) and [public comparison](../evidence/public/comparison.csv) supply deck hashes and available untimed listing fingerprints. [Supplementary hashes](free_untimed.tsv) pin 40 previously unpaired free reports from the trusted replay. Sixteen match the [pilot](../fortran/results.tsv), 23 match the [public numerical body hashes](../models/evidence/runs.tsv), and the 1,066-segment `core/reflector_soil` comes from the completed native-capacity study run. All 40 used the recorded input hashes. The two smoke profiles use the kit's own pins. The loader checks the archived input and [untimed listing](../fortran/pilot.py) before scoring, plus the native exit status and stderr wherever retained. Public free reports were archived with the deck and listing only.

A self-comparison of the historical outputs exercises reader coverage independently of the candidate. Supply saved systems and plots alongside the listings. A missing external file must fail a comparison even when the report text matches. Nine fixed and three free programs are guarded in the inventory. All 141 fixed and 147 free self-comparisons with available evidence passed. A matching report and file set still cannot establish physical validity.

This check reads only the pinned reports, decks and external files. Run it from a worktree, or change `study` to point at the archive.

```python
from collections import Counter
from pathlib import Path
from compatibility.acceptance import compare, effects
from compatibility.acceptance.inventory import fixtures

study = Path("../../.build/recovered-run")
counts = Counter()
for case in fixtures():
    if case.guard:
        counts[case.profile, "guarded"] += 1
        continue
    data, text = case.load(study)
    files = effects.load(study, case)
    score = compare(text, text, deck=data, reference_files=files, candidate_files=files)
    assert score.passed, (case.model, score.note)
    counts[case.profile, "read" if score.passed else "unverified"] += 1
print(counts)
```
