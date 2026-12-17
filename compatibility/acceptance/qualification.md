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
