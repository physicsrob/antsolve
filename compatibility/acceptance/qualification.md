# Qualifying a NEC-2 backend

Use an independent, previously unscored model selection. Freeze the
[comparison criteria](criteria.md), scorer, both reference builds and candidate
wheel before the first attempt. Passing this assessment does not authorize a release.

## Select once

1. Register shareable public models by stable identifier, source, family and
   intended use. Use a family to group variations on one design. Keep a family
   together across development and qualification. Match on provenance as well
   as input hashes. A second serialization, a frequency point and an extra
   observation do not earn extra votes. Exclude personal experiments.
2. Cover free-space and elevated dipoles, loaded wires, loops, verticals,
   parasitic and driven arrays, ground choices, networks, frequency sweeps,
   radiation patterns and near fields. Include mixed surfaces. Publish the
   distribution by source, family and feature. Choose the mix in advance,
   independently of the candidate's supported subset. Preserve a record of
   selection decisions, including any licensing, safety or dialect exclusions.
3. Identify which historical input profiles apply to each model before
   evaluating it. Record a content hash per required deck and the conversion
   recipe when a second syntax was produced. Screen historical capacity,
   fixed-column truncation, extension cards and unsafe file effects before
   executing any reference. Isolate each trusted replay with resource limits.
   A profile may be inapplicable for a documented, pre-existing reason.
   A candidate limitation never makes a profile inapplicable.
4. Freeze the selected manifest by digest. Retain all selected models even
   when the reference or candidate later fails. Use the same bytes for both
   sides. Preserve complete outputs, errors, external file effects, executable
   hashes, runtime settings and scorecards.

## Score one run

Count a model once, and only as a pass if **every** required profile passes
behavior, numerical results and printed output in the same evaluation.
Require matching file effects when applicable. Missing results, unexplained
errors, unsupported models and unverified layers count as failures. Reject
duplicate rows and results outside the manifest. Publish model, profile,
family and feature totals and every discrepancy. Do not pool diagnostic or
development runs with the independent score.

Use integer arithmetic. A score meets the numerical target exactly when
`100 × passes >= 99 × selected`. With 75 models, one failure gives 98.67%.
Seek at least 100 independent public models, across multiple sources, before
a release decision. The [combined selection](catalog.md) spans 105 eligible
models in 52 related families across three sources. The target estimates compatibility on the selected workload.
Correlated variants do not establish a population-wide confidence bound.

## Decide what to change

A high score alone does not authorize a release. Review the design, failure
modes, distribution and repeatability on a clean installation. Give priority
to common failures and plausible wrong answers. Record rare disagreements,
including their affected families, before leaving them unresolved. Once a
failure has informed an implementation change, retain the original run,
move that family to regression testing and replace it with fresh independent
coverage for the next blind assessment. Keep improved physics separate until
compatibility and design review are complete.

## Rehearse and score

The [offline scorer](qualify.py) operates on a trusted capture made by the
review team. It executes no models. Its [synthetic tests](../../tests/test_qualification.py)
exercise missing inputs, malformed reports, side files, altered selections
and the exact integer threshold. Register the selection by running
`python -m compatibility.acceptance.qualify selection.json` and publish
the SHA-256 of those bytes before capture.

The selection is a JSON object containing three fields.

| Field | Contents |
| --- | --- |
| `builds` | A map with the SHA-256 of each artifact under `candidate`, `fixed` and `free`. |
| `criteria_sha256` | SHA-256 of the reviewed [criteria](criteria.md). Archive the matching scorer revision with the run. |
| `models` | A nonempty list of objects with `id`, `source`, `family`, `features`, `fixed` and `free`. Use stable file-safe IDs, a source citation, a family and a list of feature names. |

Each profile value contains `input_sha256`, a `serialization` description and
an `effects` list of exact required output file names. Use an empty list for
an ordinary in-memory model. A profile outside the agreed scope must instead
contain only `excluded`, with the reason. Each model needs at least one
required profile. A second model with identical input bytes is rejected.
The registrar also blocks byte-for-byte reuse of the three development suites.
Family independence, provenance and representativeness still require review.

Use one archive per evaluation. Put `id`, `selection_sha256` and the actual
`builds` map in `run.json`. Under `captures/<model-id>/<profile>/`, place both
`reference/` and `candidate/` directories. Each contains the bytes consumed
in `input.nec`, an exit code in `status`, captured `stderr` and the complete
ASCII `listing.out`. Collect every external output in that side's `effects/`
directory. Leave host scratch files out of the contract. Capture errors
unchanged. The current gate expects clean completion and empty stderr, and
checks the exact set of declared outputs. [Reviewed file formats](criteria.md#saved-systems-and-plot-files)
have their own semantic and precision checks. Other file contents must match byte for byte.

```sh
python -m compatibility.acceptance.qualify selection.json \
  --digest "$PUBLISHED_SHA256" --archive "$CAPTURE" > decision.json
```

The report includes every failed or missing pair and counts by model, profile,
source, family and feature. Exit 0 means that the registered sample meets the
arithmetic target. Exit 1 means it falls short. Exit 2 indicates an invalid
registration or run. Retain the capture, software versions, build attestations
and environment separately. The scorer cannot prove which executable produced
a file, that a capture was complete, or that related designs were kept out of
development. It does not release the software.

Collect only one attempt per registered pair. The scorer rejects extra
entries under either side or the paired directory and checks the distinct
native report border for each profile. This catches accidental mixing of
fixed and free captures. The archive is a normalized extract from the
review team's run, so attribution still depends on retaining trustworthy
build and execution records.

## Isolated capture

Use the [catalog instructions](catalog.md) for staging. The [capture driver](capture.py)
recognizes only the source-reviewed input locks. It authenticates the exact
wheel, solver builds, staged bytes and manifest. It imports the installed
numerical dependencies and the frozen wheel directly in an isolated Python
process. Each native process has its own directory. Linux `prlimit` applies
a CPU limit of 3,600 seconds, a 16 GiB address space and a 512 MiB limit per
file. The driver also limits wall time to 4,500 seconds per process. The
candidate runs with one numerical thread.

```sh
python -m compatibility.acceptance.capture \
  --stage "$STAGE" --digest "$PUBLISHED_SHA256" --build-root .build \
  --wheel "$WHEEL" --output "$CAPTURE" --name phase3
python -m compatibility.acceptance.qualify "$STAGE/selection.json" \
  --digest "$PUBLISHED_SHA256" --archive "$CAPTURE" > decision.json
```

Use a new directory under `.build` for `CAPTURE`. For `GN 2` the pinned
native generator must complete without diagnostics and produce a correctly
framed finite table with matching grid dimensions and dielectric parameters.
The candidate always computes its own grid. Even a failure to create a native
table leaves the candidate attempt in the archive.

`raw/` retains each working directory, including host scratch units, the
process streams, exit status and input bytes. `captures/` holds the report,
registered input, diagnostics and file effects for the offline reader.
The normalized files can be hard links into the raw working directories.
Keep both trees unchanged. `runtime.jsonl` gives attempt durations and exit
status. `settings.json` records software versions, limits and environment.

On interruption, `--resume` with the original arguments skips **every** pair
whose working directory has been created. An incomplete pair stays incomplete.
A second attempt at a failed case belongs in a later development run.
The reference executables are for these bounded, trusted examples only.
This driver does not isolate a hostile program or arbitrary input.

## Replay a candidate against retained references

After a blind run, use the [regression driver](regression.py) to check an implementation change. Pin the original archive once. Each index entry hashes all the paths and contents of one reference extract, including errors and empty directories. Preserve that index along with the run.

```sh
python -m compatibility.acceptance.regression \
  --stage "$STAGE" --digest "$PUBLISHED_SHA256" --archive "$CAPTURE" \
  index > references.json
python -m compatibility.acceptance.regression \
  --stage "$STAGE" --digest "$PUBLISHED_SHA256" --archive "$CAPTURE" \
  replay --references references.json --wheel "$NEW_WHEEL" \
  --output "$REPLAY" --jobs 5
```

Use a new `REPLAY` under `.build`. The driver verifies the published index before copying the reference extracts and again before and after running the candidate. It changes only the wheel hash in the selection. The output includes the derived selection, run settings, provenance and one decision. A below-threshold score exits 1 after saving all records. Use the original or an explicitly reviewed scorer for a separate offline comparison of exactly those files.

```sh
digest=$(sha256sum "$REPLAY/selection.json" | cut -d' ' -f1)
python -m compatibility.acceptance.qualify "$REPLAY/selection.json" \
  --digest "$digest" --archive "$REPLAY" > reviewed-reader.json
```

For the first comparison use `7a55c3a`. For subsequent assessments also freeze the [reader policy](diagnostic-policy.md) by digest and commit. See the [results](../../docs/qualification.md). A development replay never earns a vote in a later independent sample.
