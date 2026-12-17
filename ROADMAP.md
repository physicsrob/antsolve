# Roadmap to full NEC-2 compatibility

**Finish the backend design and establish full backward compatibility before starting new features or improved physics.** The [current research](compatibility/README.md) selects a comparison strategy, demonstrates a partial implementation and measures its gaps. It does not authorize a compatibility claim. This roadmap replaces the earlier proposal preserved in the feasibility kit.

## Define what must agree

Use the January 1981 [Part II listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf) and [Part III guide](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf) as the baseline. Keep the publication, the executable and its consumers identifiable separately. Use [the qualified NEC2DX build](compatibility/fortran/README.md) for differential tests and the [restored I3 reader](compatibility/lineage/README.md) as a diagnostic. Preserve both the expected and observed behavior when they disagree. Document the grammar, precision, constants and auxiliary-file format for every supported profile.

A complete claim covers every baseline card and option, interactions across cards and jobs, supported sizes, execution order, numerical values, layout, diagnostics and auxiliary files. Track later dialect extensions in separate rows. A feature outside the present implementation remains an open requirement. A crash, an uninitialized value and a compiler-dependent file format each need an explicit disposition. Preserve their fixtures. Avoid implementing a memory fault as a compatibility feature.

## Next parallel work

These assignments are independent until their artifacts meet in the release tests. The first task for each is to make the remaining incompatibilities measurable. Avoid changes to the electromagnetic solver in this research phase.

| Owner | First deliverable | Decision the evidence should settle |
| --- | --- | --- |
| Reference and numerical comparison | Compare the same public jobs at printed precision and, where available, unrounded checkpoints along geometry, operator, RHS, solution, port and projection boundaries. Start with the [guide](compatibility/evidence/study/guide.csv), [parallel lines](benchmarks/models/parallel_lines.nec), [low dipole](benchmarks/heights/free/hf_02_g2.nec) and [finite-range Yagi](compatibility/models/free/funet-yagi.nec). | Separate input rounding, constants, approximation choices, conditioning and presentation. Determine which conventions belong in each legacy profile. |
| Geometry and input | Expand [token probes](compatibility/grammar/README.md) and [join witnesses](compatibility/evidence/boundary/comparison.csv) across signs, implied decimals, taper, transforms, symmetry, ground contact and mixed wire/patch connections. Capture the expanded segment graph, including averaged endpoints. | Freeze the lexer, geometry expansion, topology and validation interfaces. Determine when a valid legacy job needs a different topology than the feasibility solver can represent. |
| Interpreter and process state | Extend the [sequence suite](compatibility/sequences/README.md) to networks, receiving, normalized output, repeated sweeps and multi-job files. Include NGF, SOMNEC and plot files with explicit create, reopen, read and cleanup behavior. | Pin the state that belongs to a card group, a solved frequency, a job, a process or a file. Verify operator and solution invalidation separately. |
| Reports and failure behavior | Expand [reader checks](compatibility/README.md#external-readers), native negative cases and complete row-by-row reference comparisons for all 10 printed examples. Record stdout, stderr, exit status, warnings, partial listings and file side effects. | Agree on printed precision, overflow, null codes, signed zero, treatment of incomplete output and the contract for consumers that only read a projection. |
| Integration and review | Join every [requirement](compatibility/contracts/requirements.tsv) to at least one positive, negative and interaction test where applicable. Pin versions, access terms, reproducible builds and evidence hashes. | Decide whether to reuse a maintained component or implement each remaining compatibility path behind the same backend contract. Keep the independent reference out of normal candidate execution. |

Address the numerical discrepancy and input ambiguity first. A matched report can still describe the wrong antenna. The separate Fortran process is a research reference. Do not silently substitute it for an unsupported candidate solve.

## Compatibility milestones

1. **Freeze the design.** Review the [architecture](ARCHITECTURE.md), source representation, profile identifiers, state ownership, operator and factor lifetimes, power conventions, unit boundaries, result schema, diagnostics, file protocol and product provenance. Record decisions and unresolved evidence. Revisit a decision when a counterexample invalidates it.
2. **Close the first end-to-end examples.** Require the [smoke kit](compatibility/smoke/README.md), the two-execution dipole and the control programs to agree through input, geometry, execution, report and side effects. Expand the interpreter under explicit capability checks. Restore historical behavior without replacing approximations with new ones.
3. **Cover the whole legacy contract.** Implement the missing NEC-2 geometry, excitation, loading, networks, ground, wire and surface interactions, symmetry, receiving, near and far fields, normalization, coupling, file reuse and diagnostics. Exercise documented options together, including boundary capacities. Every unsupported baseline case keeps this milestone open.
4. **Qualify release candidates independently.** Freeze the implementation and acceptance rules, then evaluate reserved examples by source and family. Preserve every rejection and mismatch. Require a fresh-machine build and a repeatable comparison against the agreed profiles. A regression suite that was used during development cannot serve as the only independent test.
5. **Only after full compatibility and design review**, use the [deferred research log](compatibility/validation/log.md) to select new physics work. Treat changes as separately named, opt-in methods and keep the entire legacy regression suite. New design features, runtime backends, optimizations and user interfaces have no role in the current compatibility study.

## Numerical acceptance remains open

The [earlier targets](research/numerics.md) tested a PyNEC implementation path. They do not establish a production Fortran tolerance. Do not relax a threshold to pass an observed discrepancy.

| Boundary | Verification needed before sign-off |
| --- | --- |
| Input | Match explicit and implied values, defaulting, card identity, expanded element order and connections. Archive exact bytes before and after any client-side adaptation. |
| Operator and solution | Align unknown ordering and units. Compare well-resolved entries, matrix norms, normalized residual, condition estimate, physical complex current and every source. Record precision, pivoting, aggregation order and reuse. Test a warm result against the same cold job. |
| Output | Check job, trigger, frequency, row order, headings, width and units. Preserve saturation, overflow and null codes. Define the rounding interval at the specific field's printed precision separately from the solver tolerance. Track raw differences even when an analysis masks a near-null. |
| Measurements | Compare complex impedance in ohms, power and fields in physical units, full patterns and individual polarizations. Set absolute floors near zero, relative limits for resolved values and physically meaningful phase conventions before opening reserved results. |
| Consumers | Test independent readers against their actual retained values and omissions. Require native file behavior and independent full-section checks when a consumer discards information. |
| Physical validity | Retain independent analytical and measurement tests alongside compatibility results. Matching a historical physical error is valid regression evidence. A proposed correction must separately demonstrate improved accuracy and controlled uncertainty. |

The [75 reserved xnec2c models](compatibility/models/external.tsv) have been inspected for source, metadata and schedule consistency. Keep their 19 families together. Investigate dialects and records beyond 80 columns before passing them to legacy readers. Keep personal antenna examples out of the acceptance criteria.
