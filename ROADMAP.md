# From a feasibility study to a compatible backend

**Fund one month to decide whether to build a new core or extend an existing one.** Start with the [working PyTorch path](research/pytorch.md). The month should deliver a runnable, narrow compatibility target and a measured decision. Full NEC-2 replacement needs more work. This is a proposed sequence and set of acceptance criteria. The [research findings](research/findings.md) and [measurement digest](research/measurements.md) describe what has already run.

## First parallel research day

**Start with one existing program that reads NEC output.** Can it recover the right result for every request from a file we produce? Run three independent investigations alongside one integration effort. The observations below come from preliminary probes and archived measurements. The time boxes and success criteria are proposals.

### Agent 1 · Can a real reader recover the right results? (4–8 hours)

The [numerical checker](experiments/check_reports.py) still passed when we changed the frequency header of the `half` and `phased` reports to 100 MHz or removed it. This matters on a sweep. In [PyNEC](benchmarks/results/frequency_order.csv), `FR RP` yielded 200, 250 and 300 MHz. Inserting `XQ` yielded three copies of 300 MHz. Repeating `FR` before `RP` restored the sweep.

1. Pin one double-precision Fortran NEC-2 or nec2c build and one independent reader that accepts its reports. Capture input and output bytes, versions, hashes, diagnostics and exit status. Start with `half`, `phased`, `folded`, `manual1_loaded`, guide example 1 and those three sweep sequences. Use the target's input dialect.
2. Derive expected events independently of the candidate writer. Compare job, trigger, sequence, frequency, feed tag, absolute segment and observation grid before checking values at printed precision. Include wrong and missing frequencies, swapped feeds, reordered or repeated patterns and missing sections.
3. Deliver the paired reports, reader output and a pass or failure per request. Require the same ordered results from the independent reader on both files for each supported case. Require our comparison to catch every deliberately corrupted report. Record unsupported requests explicitly.

No independent executable and reader pair was available on the study host. Start the negative tests on saved reports while sourcing the pair. Keep external compatibility open until the independent read succeeds. Share the pinned reference and ground data with agent 2.

### Agent 2 · Where does the ground calculation diverge? (3–5 hours)

The [7.15 MHz dipole](research/ground.md) disagrees with the published GN 2 impedance by 19.69 Ω at 0.02λ. On the 21-segment wire, changing KH from 1 to 999 altered impedance by at most 0.0018 Ω across [seven heights](benchmarks/results/height_sweep.csv). A separate check at `h/λ = sqrt(0.95)/2 ± 1e−9` found a 0.0502 Ω jump even with KH set to 999.

1. Subtract the free-space matrix from GN 2 at identical geometry, basis and drive. Compare the reflected term by segment separation with [direct integration](experiments/tensor/halfspace.py). Predict switch locations from source-to-image distance before testing a 41-segment mesh and a 45° dipole.
2. Replace only the predicted contributions as a diagnostic. Re-solve for currents, feed impedance and zenith gain. Can the substitution remove at least 99% of the limiting jump on the reserved cases? Report residuals as the height step shrinks and retain the unmodified reference.
3. Return a table of predicted and observed transitions. Track the low-height discrepancy separately. It occurs below the switch and needs an independent replay with the exact inputs and ground tables. Keep GN 2 outside the supported subset until resolved.

### Agent 3 · Does PyTorch shorten a design run? (4–6 hours)

On [two small arrays](benchmarks/results/torch_grad_cost.csv) with six-point quadrature the accelerated forward and backward passes together cost about 10–11 forward calls. For five variables, centered differences plus the objective take 11 calls. Measure which choice wins on an actual optimization.

1. Reuse the [three-element Yagi](experiments/gradients/band.py), 11 training frequencies and L-BFGS objective. Compare batched tensor autograd, autograd with the CPU operator and centered differences with both the operator and direct C++/NumPy path. Include a serial tensor control. Match starting geometry, bounds, quadrature, precision, direction and CPU budget. Check derivatives away from and near the bounds.
2. Save accepted iterates and replay them separately in PyNEC at 81 segments per wire. Score elapsed optimization time to the first design reaching **5.1 dBi minimum realized gain across 101 frequencies**. The [prior design](benchmarks/results/band.csv) reached 5.20 dBi. Ninety frequencies are withheld from training. They are already known to the study.
3. Return trial data, failures, objective and solve counts, forward and backward time, validation time and peak resident memory. Prefer ordinary PyTorch if results are close. Consider a compiled derivative if backward time determines the winner. A second runtime needs a repeatable advantage over the best PyTorch path at equal quality.

### Lead · Run the published dipole through one backend

Own the ordered event format and the candidate interpreter and writer. The [guide interpreter](experiments/reference/guide.py) already separates guide example 1 into two solves. Both feed impedances agree with the NumPy control when those models go directly to PyTorch. The [single-job path](experiments/reference/listing.py) rejects the zero-tag wire.

Run the [free](benchmarks/guide/example1_free.nec) and [fixed](benchmarks/guide/example1_fixed.nec) inputs through the same backend. Preserve the excitation across `XQ`, apply the subsequent load, then emit charge and all 15 near-field samples in order. Check both solutions against the [13 published quantities per dialect](benchmarks/results/guide.csv), reporting numerical differences separately from reader failures. Hand the resulting files to agent 1 without sharing parsing logic.

**Coordination.** Freeze inputs and the event fields at kickoff. Give each agent separate output paths and preserve the study baselines. Reserve an uncontended CPU window for agent 3. At review, collect one replay command, raw evidence and one decision per assignment. If only one effort can continue, finish the reader and guide example together before broadening card coverage.

## First month

| Time | Deliverable | Decision |
| --- | --- | --- |
| Week 1 | After the first reader test, expand the reference matrix across pinned double-precision Fortran, nec2c, NEC2++, NEC-81 in Python and OpenNEC builds. Run the [public decks](benchmarks/README.md) in each supported dialect. Capture compiler options, binary hashes, constants, ground data, diagnostics, reports and two independent consumers. Review provenance for each possible code path. | Confirm the first target executable, release and report dialect. Document conflicts. If a reproducible baseline is unavailable, continue as a typed solver experiment and withhold a compatibility claim. |
| Week 2 | A source-preserving interpreter and report comparison suite for straight-wire jobs. Test the two-execution [guide example](benchmarks/guide/example1_free.nec), tag-relative feeds, multiple frequencies, later field requests and malformed inputs. Include [rotation-dependent joins](research/compatibility.md) and implied decimal places in the negative tests. Run legacy report consumers against generated reports. | Define the supported card combinations and how the engine handles blanks, repeated blocks, multiple jobs and errors. Require independent readers to return the expected frequencies, tags, quantities and ordering. |
| Week 3 | Compare the PyTorch solver and CPU operator with an adapter to a maintained engine. Prepare geometry and factors, change drives, then request currents, power and a pattern. Count fills and solves. Match grids, precision and threads. Include one process per deck, a resident worker, an installation on a clean machine and at least one forward-plus-backward objective. | Use one PyTorch API. Reuse a maintained kernel or interpreter if it meets the numerical, licensing and reuse requirements. Require evidence of a deployment or performance limitation before funding a second runtime. |
| Week 4 | A batch executable and typed library slice for named free-space inputs. Run a fresh blind set of public or independently generated cases, the negative tests and a clean machine replay. Record peak memory and cold and warm timings including output. | Publish a per-feature conformance table, remaining discrepancies and a costed decision on the next phase. A valid input producing a plausible result for unsupported physics blocks release. |

The [outside engine adapter](experiments/reference/external.py) provides a starting point for the first week. The current saved-report scanner reads selected rows. It cannot certify compatibility with arbitrary report readers. Select the two consumers based on actual workflows, for example one fixed-column parser and one parser that groups sections by job and frequency.

## Numerical gates

Pin the target and normalize units and observation ordering before comparing. Keep printed and in-memory tolerances separate. The first four rows below were used in the [tensor comparison](experiments/tensor/compare.py). The remaining rows propose additional qualification checks.

| Boundary | Proposed acceptance criterion |
| --- | --- |
| Operator | Worst entrywise relative error ≤ 1e−6 where the reference entry exceeds 1e−6 of the largest magnitude. Also retain a full Frobenius norm. |
| Physical current | Relative complex 2-norm ≤ 1e−5. Reconstruct the physical current before scoring. |
| Ports | Relative complex 2-norm ≤ 1e−4. Also compare each feed in Ω and flag weakly excited ports. |
| Radiation | Maximum absolute total gain error ≤ 0.01 dB down to 60 dB below peak. Compare both complex polarizations across the whole grid including nulls. |
| Power and fields | On well-scaled cases start with 1e−5 relative error on accepted power and complex field norms. Use physically stated absolute floors near zero. Include sampled near E and H separately. |
| Input and reports | Exact record identities, event count and order, section layout and field widths for the selected profile. Account for quantized coordinates, round each quantity once to target precision and test that the reader recovers the numerical interval. |
| Numerical quality | Preserve normalized residual, a condition estimate and any fallback. Use high-accuracy small cases, mesh studies, invariants and known failure examples. Treat power imbalance as a diagnostic even when both solvers agree. |
| Reuse | A cached result must pass the same tests as a cold solve. Instrument the number of fills, factorizations and solves. Exercise every invalidation rule, including small changes to ground or geometry. |

Require all applicable current cases, including the 59 wire comparisons and [192 variations](benchmarks/results/challenge.csv), to continue passing as each feature enters the supported subset. Keep five Sommerfeld–Norton cases visible as pending until they qualify. Future profile changes require a new reference run. Preserve the old artifacts and explain any differences. A blind set should be selected after freezing the implementation. The existing challenge is now a regression set.

## Order of expansion

1. **Free-space wires.** Start with GW, GE, EX 0, FR, XQ, RP, EN and comment records. Cover ordinary and off-center dipoles, a loop, crossed elements, the folded dipole and several disconnected antennas. Add the LD, PQ and NE behavior in example 1 behind explicit capability checks. Reject unsupported options with source locations.
2. **Topology and material response.** Add generated geometry, transformations, symmetry, junctions, the extended kernel and loads. Use W4RNL radius sweeps, close conductors, multiway connections and negative tests. Include plane-wave excitation, conductor loss and near-field checks. An acute fan with a nonphysical power integral must remain discoverable in diagnostics.
3. **Ground.** Qualify perfect images and the simple reflection model first. In parallel, isolate the historical Sommerfeld table generation, interpolation, correction and far-distance transitions. Compare with [the direct integral](research/ground.md) across more soils, heights, frequencies, orientations and short spacings. Resolve the disputed [40 m band cases](research/ground.md) against independent pinned ground data. Reject unsupported GN 2 requests until the named target agrees. Never substitute GN 0 silently.
4. **Networks and surfaces.** Generalize the [TL and NT response experiment](experiments/tensor/responses.py) through explicit terminal conventions and check passive power and reciprocity. Include examples 2 and 5. Add patch current reconstruction, both wire–patch coupling directions and attachment constraints using examples 4 and 6. Exercise scattering from example 7. Retain non-wire counts and output sections in the public API.
5. **Complete jobs.** Expand to additional field requests, observation formats, multi-job files, symmetry reduction, control interactions and Numerical Green’s Function jobs. Version the supported binary file formats independently. State which decks require preprocessing or external data. Keep the label “NEC-2 compatible” scoped to a documented target and coverage table.

## Invest only where the measurements justify it

| Question | Next discriminating experiment | What would change the plan |
| --- | --- | --- |
| Which small jobs justify a faster kernel? | Repeat [the core workload suite](research/speed.md) on another CPU. Include a few requested directions, full patterns and the slow ground cases, especially the inverted V. | Use a measured geometry and output crossover to choose a kernel. Preserve the numerical profile and all requested directions. |
| Does the measured block reuse transfer to a PyTorch solver? | Repeat the [five-position timings](research/performance.md) with tensor block fills and factors. Measure memory and time to break even at several grid sizes. Include connected edits and poor pivots. | If output dominates, cache independent field columns or stream fewer requested observations in the typed API. Keep all requested legacy output. |
| Is dense LU enough? | Use larger arrays with the same physics, mixed geometries, multiple right-hand sides and full residual checks. Compare block-preconditioned iteration including preconditioner construction, memory and field error. | Add an iterative path only where it wins the complete workload or enables otherwise infeasible sizes reliably. |
| Should the runtime use a GPU? | Run cold and resident solves on specified hardware. Include compilation, host transfers, all requested fields and a full sweep. Compare with a tuned CPU using the same structure reuse and complex precision. | A reproducible workload crossover can justify a device backend. A faster fill by itself cannot. |
| Are gradients a product feature? | Compare ordinary autograd, recomputed tiles and a compiled derivative for wall time and peak memory per optimization step. Check directional derivatives on branched wires and ground across step sizes and within valid domains. Validate designs on withheld frequencies, alternate meshes and paired dimensional perturbations. | Ship a bounded design mode only if improvements persist in the intended numerical profile and differences near branch changes are flagged. |
| Is physical error small enough? | Reconstruct a better specified range experiment. Include impedance, both principal planes, efficiency, sidelobes and uncertainty. Use the [NBS discrepancies](benchmarks/nbs/README.md) as regression questions. | If model uncertainty dominates the requested result, improve the model or disclose its limits before spending effort on tighter algebraic tolerances. |

Every public release should carry a small, self-contained set of familiar decks with provenance and expected numerical checks. Keep personal applications optional and outside the published acceptance criteria. The proposed product is a simulation backend. A graphical interface and hosted service are outside this work.
