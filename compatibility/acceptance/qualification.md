# Qualifying a NEC-2 backend

This is a protocol for a future independent test. It makes no release claim.
The [development criteria](criteria.md) are a starting point for review.
Freeze the approved version, both reference builds and the candidate commit
before scoring the first reserved model.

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
a release decision. The existing reserve comprises 75 models from 19 related
families. The target estimates compatibility on the selected workload.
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
compares declared external outputs byte for byte. A file protocol requiring
its own numeric reader remains unverified until that reader is reviewed.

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
