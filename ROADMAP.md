# Roadmap to practical NEC-2 compatibility

The third release candidate adds [power and reciprocity checks](docs/diagnostics.md) and [models of the feeder and its surroundings](docs/ladder-fed-doublet.md). The installable backend runs [two methods](docs/solver-interface.md) on NEC decks and physical wire designs. Its [validation record](docs/validation.md) preserves the historical first results and the remaining exceptions. The independent 99% objective remains open. The [release checklist](docs/release.md#before-publication) covers outstanding distribution decisions.

## Define what must agree

The [coupled surface calculation](docs/assemblies.md) has its own checks for
[a single block](experiments/joint/README.md) and for [bent conductors,
multiple drives and several materials](experiments/assembly/README.md).
The [site and dipole checks](experiments/field/README.md) cover
ground, dielectric walls and insulation touching a conductor.
[Insulated lines and the dipole measurement](experiments/lab/README.md)
separate numerical convergence from agreement with hardware.
The [insulated doublet](docs/insulated-doublet.md) combines bends,
insulation, soil and a nearby wall. Its [validation study](experiments/sleeve/README.md)
checks each part of the calculation separately and then together.
These studies add no cards to the compatibility profile and contribute
no cases to the score below.

Use the January 1981 [Part II listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf) and [Part III guide](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf) as the baseline. The [reconstructed executable](compatibility/printed/README.md) is the fixed-column reference. Treat the [qualified NEC2DX build](compatibility/fortran/README.md) as a separate free-field target. Keep the [restored I3 reader](compatibility/lineage/README.md) as a diagnostic. Preserve both the expected and observed behavior when the guide, listing, host or port disagree. Document grammar, precision, constants, capacities and auxiliary-file format for every supported profile.

## How to measure 99%

Divide the number of passing models by the number of models selected for acceptance. Count each model once. A pass requires all three layers to agree on the same run.

| Layer | What counts as agreement |
| --- | --- |
| Behavior | The same antenna, connectivity, sources, loads, execution sequence and requested observations. |
| Numerical results | Use the profile's historical constants, approximations, integration rules and branch decisions. Compare physical quantities within limits set in advance for each observable. |
| Printed output | Match required sections, order, identifiers, units, columns and formatting rules. Allow numerical differences consistent with the agreed tolerance and printed precision. |

Use three suites to decide where to spend time.

- **Acceptance.** Select representative public models by family and intended use before evaluating the candidate. Include common wire antennas, arrays, ground options, loads, networks, sweeps and patterns. Count unsupported, failed and unverified cases in the denominator. Report counts by family and input profile. Duplicate serializations and individual pattern rows earn no extra credit.
- **Diagnostics.** Use small controlled examples to isolate discrepancies. Keep exact comparisons for debugging. The existing 150-input studies mix controls and real examples, so their exact-match counts do not measure the 99% target.
- **Edge cases.** Timebox rare discrepancies. Save a minimal example, document the impact and move on. Revisit cases that affect ordinary models or risk a plausible but incorrect result. Reject unsupported inputs clearly.

The [requirements matrix](compatibility/contracts/README.md) tracks gaps beyond the acceptance suite. Rare host-specific diagnostics, historical memory limits and compiler quirks can remain documented exceptions. Keep failures in their original suite even when they are expensive to investigate.

## Current implementation

[Phase 3](docs/phase3.md) covers the previously outstanding manual restart, native saved files, interior boom junctions, repeated wire and patch geometry, and NEC2DX plots. All 288 inventory pairs with an available trusted reference pass. Twelve missing profile comparisons keep the full development score at 138/150. Keep those limits visible, along with the earlier [Phase 1](docs/phase1.md) and [Phase 2](docs/phase2.md) results.

The [architecture review](docs/architecture-review.md) settled the package boundaries and the lifetime of parsed geometry, numerical systems, solutions, host arrays and output products. The [low-level adapter](docs/backend.md#use-a-wire-calculation-in-pytorch) exposes ordinary wire solves. The [physical wire API](docs/design.md) supports both methods for design. [Mesh selection](docs/meshing.md) is an explicit client operation. A small change across cuts provides limited evidence about sensitivity and cannot establish conservation or accuracy.

The [two independent assessments](docs/qualification.md) passed 41/105 and 66/82 previously unseen programs, respectively. Their [development replays](compatibility/acceptance/evidence/phase3/dev6/README.md) measure repairs on disclosed examples. Both historical first attempts remain below the 99% objective. All programs that informed implementation or review now belong to the development suite. A new independent decision needs different public designs and [registration](compatibility/acceptance/qualification.md) before any candidate run.

**Pause model collection.** Use [`make check-compatibility`](compatibility/acceptance/check.md) against the frozen dev6 baseline and the five subsequent spot checks. Keep the three known public exceptions and twelve guarded inventory comparisons visible. Verify each change by input and profile. Preserve the independent 99% objective for a future qualification decision. Maintain separate checks on manual examples, file handoffs, surface models, incident waves, gradients and rare options.

The [solver interface](docs/solver-interface.md) separates the antenna and requested measurements from the numerical representation. Shared NEC-2 collocation and integrated wire testing both complete the [113-case replay](experiments/solvers/README.md) and the overlapping [87-program audit](experiments/solvers/coverage.md). That includes Sommerfeld ground, kernel controls, external circuits, mixed structures, incident waves and [saved systems](experiments/solvers/checkpoints.md). Only the original NEC-2 calculation reads and writes historical factors. These development cases contribute no new independent qualification results.

The [two-solver review](docs/solver-architecture-review.md) settled where to bind a method, solve terminal circuits, reuse a saved system and run a geometry search. Keep both methods available through the same public interface. The [six Yagi tests](compatibility/validation/nbs.md) cannot rank them on gain. The [close-pair test](experiments/solvers/radii.md#equal-radii-and-gradient-tracking) shows why to check integration order at fixed cuts before changing the mesh.

The [wire solver study](experiments/solvers/default/README.md) repeated the earlier failure cases and tested the new equations on eight withheld cylinder configurations. Both interfaces now use those equations by default. [Compatibility mode](docs/solver-interface.md) is an explicit calculation on the original cuts. Keep both covered by the release checks. The wire calculation still issues [accuracy warnings](docs/galerkin.md#where-to-check-a-result) for close parallel conductors and wire-to-surface contacts.

Antsolve's separate [surface interface](docs/assemblies.md) resolves circumferential current and can join [a tube to a sheet](docs/bond.md). The [fixture comparisons](research/validation/reconstruction/README.md) cover finite screens, dielectrics in contact and continuous insulation on a loop. The largest open questions are the drive and measurement planes, insulation touching soil and the effect of missing apparatus dimensions. Keep the measured response, numerical resolution and energy checks separate for each test.

## What the earlier research resolved

- We can rebuild the fixed-column reference, run all ten manual examples and compare [11,038 readable printed cells](compatibility/paper_tables/README.md). The [direct candidate trial](compatibility/printed_candidate/README.md) measures 106 pairs across 150 fixed inputs. Eleven of those pairs still lack storage diagnostics. All 106 have numerical differences.
- PyTorch solves captured matrices from both the [1981 program](compatibility/trace_1981/README.md) and the [NEC2DX port](compatibility/intermediates/README.md) with a maximum relative coefficient discrepancy of 2.06 × 10⁻¹³ on 14 and 12 examples respectively. Independent assembly raises the maximum to 0.00828. This makes electrical scaling, matrix construction and projection the first numerical priorities.
- Use the [evidence index](compatibility/coverage/README.md) to inspect a contract, its controls and its next open question. A link alone is insufficient for sign-off. The [46 diagnostic entries](compatibility/diagnostics/README.md) distinguish observations, implementation-specific failures and unsafe paths.

## Earlier research assignments and remaining boundaries

These assignments defined the earlier research phase. The [installed backend](docs/backend.md) now covers a portion of each boundary. Use the evidence links for work on the remaining gaps.

| Owner | First deliverable | Decision the evidence should settle |
| --- | --- | --- |
| Reference and numerical comparison | Use the [captured historical arrays](compatibility/trace_1981/README.md) to isolate the first differing entries in the dipole, parallel wires and finite-range Yagi. Keep the capacity controls separate. Classify weak components crossing the print floor. | Establish component-specific acceptance limits and exact legacy conventions to implement after review. Keep the independent native system available to test the tensor solve. |
| Geometry and input | Specify [comment case](compatibility/grammar/README.md#comment-labels-in-the-1981-listing), [GM tag conflicts](compatibility/changes/README.md), [ground and junction tests](compatibility/joins/README.md) and [saved patch subdivision](compatibility/patch_join/README.md). Check tapered and mixed connections. | Freeze the lexical record, segment graph, oriented surface data, saved and added ranges and the order in which validation runs. |
| Interpreter and process state | Model [loaded files](compatibility/ngf/README.md), [network factor lifetime](compatibility/lifetimes/README.md), [table limits](compatibility/limits/README.md) and [frequency scaling history](compatibility/surfaces/README.md). Assert the event trace before integrating the next solver path. | Identify state owned by the declaration group, frequency, job, process and external artifacts. Specify invalidation separately for operators, right-hand sides, terminal factors and observations. |
| Reports and failure behavior | Extend the independent [reader](compatibility/reports.py) to missing table families in the manual examples. Handle continuation, partial reports, signed zero, overflow and subcomponents below the print floor. | Decide which output and file effects are exact requirements and which are host-specific. Keep the 16 unobserved diagnostics in the backlog unless they affect common inputs. |
| Integration and review | Choose representative families and map common failures to the [requirement matrix](compatibility/contracts/requirements.tsv). Audit test independence, provenance, replay caches and what is safe to share. | Freeze acceptance criteria and approve reference profiles before running reserved families. Maintain a separate product implementation and independent oracle. |

Prioritize work that prevents a wrong answer or unblocks many ordinary models. Start with electrical scaling and input interpretation. A matched report can still describe the wrong antenna. The separate Fortran process is a research reference. Do not silently substitute it for an unsupported candidate solve.

## Compatibility milestones

1. **Freeze the design.** Review the [architecture](ARCHITECTURE.md), source representation, profile identifiers, state ownership, operator and factor lifetimes, power conventions, unit boundaries, result schema, diagnostics, file protocol and product provenance. Record decisions and unresolved evidence. Revisit a decision when a counterexample invalidates it.
2. **Close the first end-to-end examples.** Use the [fixed](compatibility/smoke/fixed.md) and [free](compatibility/smoke/README.md) smoke kits, the two-execution dipole and the control programs to check input, geometry, execution, reports and side effects under the three-layer policy. Expand the interpreter under explicit capability checks. Restore historical behavior without replacing approximations with new ones.
3. **Prioritize common failures.** Start with dipoles, Yagis, loops, verticals and arrays. Address ground, loading, transmission lines, networks, sweeps and output options that block those models. Rank surface, file reuse and specialized excitation work by observed impact.
4. **Qualify release candidates independently.** Freeze the implementation and acceptance rules, then evaluate reserved examples by source and family. Preserve every rejection and mismatch. Require a fresh-machine build and a repeatable comparison against the agreed profiles. A regression suite that was used during development cannot serve as the only independent test.
5. **Separate physical validation from historical compatibility.** Apply the [physics research log](compatibility/validation/log.md) to [two interchangeable solvers](ARCHITECTURE.md#two-interchangeable-solvers). Retain the entire NEC-2 regression suite. Record independent observations against each physical claim. The [wire](experiments/galerkin/README.md) and [bend](experiments/bends/README.md) studies led to the default solver. Keep the [surface calculations](docs/assemblies.md) explicit when those details change the physical model. User interfaces remain outside this project.

## Choosing numerical tolerances

The [earlier targets](research/numerics.md) tested a PyNEC implementation path. They do not establish a production Fortran tolerance. Do not relax a threshold to pass an observed discrepancy. Stop investigating ordinary floating-point variation once it falls within the agreed bounds and preserves behavior. A changed wire connection or a missing pattern row is a behavioral failure even when the numerical difference that triggered it is tiny.

| Boundary | Verification needed before sign-off |
| --- | --- |
| Input | Match explicit and implied values, defaulting, card identity, expanded element order and connections. Archive exact bytes before and after any client-side adaptation. |
| Operator and solution | Align unknown ordering and units. Compare well-resolved entries, matrix norms, normalized residual, condition estimate, physical complex current and every source. Record precision, pivoting, aggregation order and reuse. Test a warm result against the same cold job. |
| Output | Check job, trigger, frequency, row order, headings, width and units. Preserve saturation, overflow and null codes. Define the rounding interval at the specific field's printed precision separately from the solver tolerance. Track raw differences even when an analysis masks a near-null. |
| Measurements | Compare complex impedance in ohms, power and fields in physical units, full patterns and individual polarizations. Set absolute floors near zero, relative limits for resolved values and physically meaningful phase conventions before opening reserved results. |
| Consumers | Test independent readers against their actual retained values and omissions. Require native file behavior and independent full-section checks when a consumer discards information. |
| Physical validity | Retain independent analytical and measurement tests alongside compatibility results. Matching a historical physical error is valid regression evidence. A proposed correction must separately demonstrate improved accuracy and controlled uncertainty. |

The first assessment screened [75 xnec2c models](compatibility/models/external.tsv) and 34 programs from other libraries. It retained 105 programs from 52 families with applicable historical inputs. These families now belong to development. Keep the [results](docs/qualification.md) separate from further independent assessments.
