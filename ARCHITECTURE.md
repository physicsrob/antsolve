# Architecture of the NEC-2 simulation backend

**Use one numerical core behind an ordered NEC job interpreter and a typed solver API.** Stabilize both interfaces and the data model, and meet the [99% compatibility target](ROADMAP.md#how-to-measure-99) before adding new physics or features. The engine has no user interface. The typed design below is a proposal wherever the research tree has no implementation.

## Decisions from the compatibility study

| Decision | Evidence and consequence |
| --- | --- |
| Choose the grammar per input, and the report dialect independently. | [One column](compatibility/lineage/README.md) can change the segment count by a factor of ten. Preserve original bytes, line numbers and field positions. Distinguish fixed I3, fixed I3 with blank-as-zero, Sun-4 I4 geometry and the free parser. Record any adaptation. |
| Version each comparison target. | Use the [1981 reconstruction](compatibility/printed/README.md) for historical fixed inputs and [NEC2DX](compatibility/fortran/README.md) for qualified free inputs. Keep guide intent, program behavior, port extensions and host adaptations distinct. The [package profile](necneo/kernels/profile.py) preserves the independent historical constants. The earlier PyNEC constants remain in the research tree. |
| Interpret a program, including state changes that print nothing. | [Source and load groups can remain pending](compatibility/sequences/README.md). Track the current group, restart point, pending drives and loads, active operator, solved state, field requests and print selections separately. Model a job boundary and a process boundary separately because the grid and numerical Green's function files can outlive a job. |
| Keep the solver unaware of card order. | The [execution stream](necneo/program.py) carries the effective state and separate decisions to announce a frequency, rebuild an operator, solve and project a field. The [backend](necneo/backend.py) reuses both the matrix and its LU factors on drive-only restarts. Results and report events are different objects. |
| Validate capabilities before committing output. | Reject an unverified connection, source or ground model with the line number. Retain raw values and reportable failures. The current batch path resolves the whole file, buffers output and opens a new destination only after rendering. A future streaming path needs equivalent all-or-nothing handling. |
| Test the output independently. | Keep the [report reader](compatibility/reports.py), native execution and candidate writer separate. Compare job identity, control echoes, topology, units, sample order and layout first. Evaluate printed values, application projections, diagnostics and external files independently. |
| Separate backward compatibility from physical validity. | Preserve known anomalies. The [physics log](compatibility/validation/log.md) defines later experiments against theory, invariants and measurements. No replacement kernel is enabled. |

The [installed package](docs/backend.md) accepts a subset of wire, surface and mixed jobs. A record retains its text and line, decoded numbers and the full original file. The package resolves tag-relative terminals and [solves NT and TL networks](docs/networks.md) with voltage sources. Full field spans, durable public factor objects, numerical Green's function files, side-file effects and an exhaustive error contract remain design work. See the [current evidence](docs/phase2.md) and [release criteria](ROADMAP.md).

## Implemented boundaries

`necneo` is the only installed package. Its [interpreter](necneo/program.py) and [model](necneo/model.py) turn original bytes into ordered, immutable requests. They borrow the measured rules of the older wire interpreter. The interpreter owns active and pending declaration groups. A change in the excitation or circuit may use existing structure factors. A change in frequency or structure invalidates them. Repeated observations use the previously solved currents. The [backend](necneo/backend.py) checks the effective model and job alongside each reuse decision. State is local to one execution iterator.

The [PyTorch kernels](necneo/kernels) accept physical geometry in metres. The [mixed operator](docs/mixed.md) adds two source and test directions per expanded patch, with a separate contact map. The complete structure has one complex128 dense matrix. A [network](necneo/networks.py) acts on wire terminals using the same factors. [Incident waves](docs/incident-kernel.md) replace the drive. Tensor overrides for continuous wire geometry preserve derivatives under the [tested conditions](docs/gradients.md). A geometry change requires fresh electrical geometry, basis, matrix and factors.

[Sommerfeld table state](docs/ground-lifetime.md) belongs to the input stream across `NX`, with one compatible complex permittivity. The [generator](docs/somnec.md) uses scalar adaptive integration and a bounded cache of immutable values. The numerical path takes explicit grids and interpolates in PyTorch. [Magnetic near fields](docs/ground.md#near-fields) over this ground depend on the input profile. Changing the printed layout never changes that choice.

`execute(program)` yields structured results with read-only host data. It keeps mutable solver storage separate from returned geometry. `simulate` collects results and defers formatting. The [writer](necneo/writer.py) receives the ordered program and results only. It cannot trigger another solve. The [file adapter](necneo/__main__.py) renders the entire job before publishing a new output file. The [independent comparator](compatibility/acceptance/README.md) loads authenticated native decks and listings from outside the wheel. It has no role in simulating an input.

The [earlier prototype](compatibility/backend.py) remains available for the archived research comparisons. Its NumPy and experimental extension paths are outside the installed simulation backend.

## A concrete use case

An application evaluates an antenna at 101 frequencies, tries 20 relative phases at each frequency, and then requests one high-resolution pattern. The expensive mistake would be to factor 2,020 matrices. At a fixed geometry, material model and frequency, the interaction matrix is independent of those voltage phasors. Factor once per distinct operator. Solve for the independent source columns once, combine the resulting currents or complex fields for all phases, and normalize power separately. Request the expensive pattern on the selected solution. If a legacy job asks for all patterns, emit them all in its requested order.

This decomposition already has several precedents in NEC's [control stages](https://www.nec2.org/part_3/control.html) and [Numerical Green's Function facility](https://www.nec2.org/part_3/ngf.html). The opportunity is to expose the lifetimes explicitly, prove when reuse is valid, and make the savings available to callers without rewriting decks.

## Boundaries

```text
NEC bytes → source records → ordered interpreter ──────────────┐
                                                             ↓
Typed model + analysis request → geometry → electrical state → operator
                                                               ↓
                                                     factor or preconditioner
                                                               ↓
                                      source columns → coefficient solution
                                                               ↓
                            physical currents → ports, fields, power, diagnostics
                                                               ↓
                                      structured results → ordered report writer
```

| Object | Contains | Lifetime and identity |
| --- | --- | --- |
| Source document | Original bytes, record type, field spans, blanks, comments, file offsets | One input revision, with a specified dialect |
| Execution event | Sequence number, job, solve request, observations, state version | One interpreter transition, retained for report ordering |
| Geometry | Original endpoints, expanded SI elements in input order, pre- and post-connection coordinates, signed links, tags, symmetry and saved-element ranges | Until topology, physical geometry, saved input or profile changes |
| Electrical state | Frequency in Hz, wavelength and scale history, normalized lengths, areas and radii, sparse A/B/C maps, image conventions, grid identity, load response | Per frequency, formulation and relevant history |
| Operator | Tested field map M, basis, source injection and current reconstruction maps | Reusable for new source amplitudes and independent right-hand sides |
| Factorization | LU, pivots, residual diagnostics, partition plan and storage backend | Tied to operator identity, scalar type, numerical path and device |
| Solution | Source metadata, coefficients, physical currents, per-port power and impedances | Can service additional observations |
| Observation | Requested points, sample ordinals, fields, accepted power, normalization source, retained range, units and warnings | Bound to solution, request and measurement conventions |
| Report | Projection of execution events and their results into a selected format | Streaming, deterministic order, no solver state |

Choose the input and output dialects independently. One fixed-width reader scales the literal `3` differently in geometry and control fields. The measured C++ reader can silently reinterpret a fixed record. A leading zero in the coordinate fields changed every current row as text without changing a single value. Reuse the numerical state across print styles and test the writers against unrounded data.

**Ordering and reuse are different concerns.** Emit every requested event even when two events refer to the same numerical solution. Determine state transitions in order. Independent frequencies may run in parallel after that step. A historical sweep may rescale the previous geometry at each frequency. A fresh solve at each frequency changes some [printed fields](compatibility/surfaces/README.md#two-controls). Keep ordered scale values in the execution plan. Bound the result buffer and apply backpressure. Isolate per-job scratch space and make files carried across jobs explicit.

### The compatibility layer

Keep a lexical record of original signs, field widths, blanks and raw numbers before interpreting defaults. Card groups have replacement, accumulation and termination semantics. Implement a state machine with explicit commit points for geometry, excitation, networks, loads and pending observation requests. Resolve tag-relative references only after the relevant geometry is finalized. Diagnostics should point back to the source line and expanded segment. Distinguish an unsupported card from an invalid card. Reject an unsupported dependent job before producing plausible partial output.

Define a compatibility profile as a versioned combination of input grammar, execution rules, physical constants, historical kernel choices, solver tolerances and report dialect. A Fortran profile requires evidence from a pinned Fortran build. A PyNEC parity test cannot establish it. Preserve interpretable quirks under named profiles. Do not silently copy all quirks of the first available reference. The [execution and endpoint experiments](research/compatibility.md) demonstrate why. The probe found a near-connection rule that changes under a rigid rotation. Retain both the supplied endpoints and the resolved coordinates. Record every displacement and any pair that satisfies only one segment’s threshold. Resolve the graph before looking up a cached operator.

### Contracts exposed by the reference runs

| Boundary | Rule for the implementation | First test that should fail if the rule is broken |
| --- | --- | --- |
| Expansion and tags | Resolve addresses against the finalized element order and the selected MOVE rule. Keep the absolute element ID alongside the input tag and ordinal. | [Copying a zero tag](compatibility/changes/README.md) selects 11 or 18 depending on the target. |
| Connection search | Expand using the target arithmetic. Query each end with its own segment length and the ordered search. Save directed links before averaging or snapping. | [Two 5 m wires](compatibility/joins/README.md) have identical rounded coordinates and different ground links. Reordering unequal wires can trigger a diagnostic. |
| Solution state | Version the declared network separately from the terminal system actually factored and solved. Capture provenance when reporting a reused result. | After [an incident wave and XQ](compatibility/lifetimes/README.md), two definitions print while just one affects the current. |
| Saved geometry | Identify a loaded file by content and format. Keep saved symmetry and dimensions apart from the combined report, added-element numbering and constraints. | [Transforms](compatibility/ngf/README.md) leave saved wires in place. A [saved patch join](compatibility/patch_join/README.md) retains the old ID and adds ten unknowns. |
| Ground | Identify both the sampled grid and the algorithm using it. Keep units, frequency, soil convention and executable version with the observation. | Two [NEC-81 implementations](compatibility/ground_reference/README.md) give opposite reactance signs at the same low height even after controlling for the table. |
| Projection | Attach retained samples to the request by ordinal. Carry the requested, computed and printed angles separately, and record which samples set the reference level. | [Two cuts](compatibility/limits/README.md) print a 2.14 dB maximum but a −9.15 dB normalization reference. |
| Output and storage | Declare the matrix path, requested scratch files, actual side effects and per-table representation. Report genuine timings only. | The [earlier prototype](compatibility/printed_candidate/README.md) omitted storage notices. The package labels its historical partition as emulated and records the actual LU time. |

The practical unit of compatibility is a recorded run. Retain the exact deck and input-file hashes, selected profile, state transitions, effective source and operator, emitted records, termination and resulting artifacts. Check a failure against the expected stopping point and output prefix. A process can return zero after an invalid card. An unsafe memory access observed in historical source gets a bounded refusal and an explicit incompatibility record.

### The numerical core

The [1981 traces](compatibility/trace_1981/README.md) and the [NEC2DX matrix experiment](compatibility/intermediates/README.md) support a small numerical interface. Use double-precision PyTorch as the development baseline and make every assembly implementation supply the same oriented matrix and right-hand side. On 14 historical and 12 port inputs the ordinary Torch solve on captured Fortran arrays differs from native coefficients by at most 2.06 × 10⁻¹³. The original independently assembled coefficients differed by as much as 0.00828. The [package wire kernel](docs/numerics.md) reduces that maximum to 6.06 × 10⁻¹¹ on the same 14 historical inputs.

Match historical constants, approximation choices, cutoff tests and quadrature rules. Allow modern linear algebra, vectorization and parallel reductions. Bitwise agreement is unnecessary. Preserve arithmetic order where it changes an observable decision, as in the [clipped horizon samples](compatibility/joins/README.md#ground-boundary-controls).

Separate the mathematical operator from its numerical representation. The recovered disk path factors the transpose without conjugation and solves accordingly. On three measured jobs the orientation changed pivot choices and weak printed fields without changing any total gain. Include factor orientation and pivot order in diagnostic traces. Evaluate near-zero component levels separately while retaining every raw difference.

Represent basis maps sparsely and geometry in contiguous arrays. For a wire solve, the electrical state exposes functions to inject impressed voltages, form tested-field blocks, project coefficients to physical currents and evaluate complex fields. This also defines the reverse operations needed for gradients. See the [equations](research/numerics.md).

- Build dense blocks by partitioning observer rows, evaluating constant, sine and cosine source fields together and applying the sparse source support. Select specialized kernels outside the innermost loops. Keep a slow path for unusual ends, high valence or unsupported vector shapes.
- Develop with float64 geometry and complex128 fields and matrices. Ship pivoted general complex LU first. Retain matrix norm, condition estimate, residual and an estimate of numerical quality. A successful factorization alone says little about physical validity.
- Keep source and measurement maps explicit. Return both the expansion coefficients and physical center currents where requested. Expose port admittance and impedance with stated termination and reference assumptions. Avoid explicit inverses when linear solves suffice.
- Keep the expert operator interface small. It needs block evaluation, application, conjugate-transpose application and access to the preconditioner or factors. A matrix export is optional and includes orientation, units and normalization. This supports dense, structured or iterative implementations.
- Represent surfaces as separate element and testing families, including wire–patch coupling in **both** directions, new junction constraints and reconstruction maps. The operator contract must allow the coefficient count and observation count to differ.

### Precision policy

Keep the precision of geometry, assembly, factorization and residual checks explicit at the solver boundary. Record the actual dtypes and device with the run. Keep precision independent of the NEC input and report formats.

Double precision is the compatibility baseline. The [14-system CPU comparison](compatibility/trace_1981/README.md#solve-precision) makes mixed precision a promising option to benchmark later. Choose the production default from end-to-end accuracy, runtime and peak memory on representative hardware. Test assembly as well as solving. A mixed solve needs a residual check and a fallback to double precision if refinement stalls. The current backend exposes no precision switch.

### Reuse and invalidation

Prefer explicit objects owned by the caller. An optional workspace can cache them within a byte budget. Keys must encode every dependency that affects the value. Repeated physical geometry with reordered segments requires a verified permutation or a fresh operator. Geometry comparisons for cache reuse use exact versioned identity after normalization. Near-equality is a modeling decision with its own diagnostic.

| Change | Retain | Recompute or validate |
| --- | --- | --- |
| Output precision, report sections | All solved state | Writer only |
| Observation grid | Coefficients, currents, input power | Field projections on the new grid |
| Phases or amplitudes in a solved port span | Operator, factors, solved source columns | Complex linear combination, accepted power and derived gains |
| A new excitation column | Operator and factors when its impressed-field model permits | New right-hand side, backsolve, observations |
| A two-port or terminating impedance on prepared terminals | Base antenna operator, unit responses and projected complex field columns at unchanged angles | Terminal admittance system, source current including network current, power and gain |
| One lumped series load | Unloaded operator, optionally its factors | Sparse row update with a small-system conditioning check and full residual |
| A disconnected moving subassembly | Frozen block and its factors | Both coupling blocks, changed block, reduced solve, induced currents |
| Changed connectivity, touching parts, segmentation or tags affecting a load | Only independently verified components | Rebuild affected support, mappings and dependent operators |
| Frequency, medium, ground model or kernel | Unscaled geometry and verified connection graph | Recompute electrical geometry, including historical scaling history, interactions and factors. Key grid reuse by soil, frequency and generator. |
| Changed input Green's function file | Deck bytes and unaffected syntax | Re-read immutable geometry, partition, saved factors and fields. Resolve all dependent addresses and invalidate affected jobs. |
| Numeric precision or device | Model and source semantics | Device data, factors, tolerances, reproducibility metadata |

For an ideal voltage source sharing its segment with a network, keep source current distinct from wire current. In the [example 5 experiment](research/numerics.md) they differ by a factor of eight in magnitude. Compile network cards into a small nodal admittance system where possible. When a lossless line is a multiple of half a wavelength, use an explicit voltage constraint or return a typed unsupported condition.

For a stationary environment E and a movable assembly A, split M into blocks. Compute `U = solve(M_EE, M_EA)` and `v = solve(M_EE, q_E)`, then solve

```text
(M_AA − M_AE U) x_A = q_A − M_AE v
x_E = v − U x_A
```

This is ordinary block Gaussian elimination. It is exact for a nonsingular, unchanged environment block in exact arithmetic. A badly conditioned environment block can spoil the reduction even when the complete matrix is usable. Fall back to full pivoting and record why. Extend the partition to include any basis support that crosses the cut, or invalidate it. The [experiment](research/performance.md) validates the disconnected case. It does not validate arbitrary geometric edits.

## Language and runtime choice

**Keep one implementation of the simulation in PyTorch.** Use Python for deck interpretation, topology, plan construction and formatting. Use real float64 and complex128 tensors for parameters, electrical geometry, basis weights, operator entries, factors, responses, observations and objectives. Let an application call ordinary PyTorch optimizers. Keep Python control flow out of the repeated segment-pair work. The current NumPy path is useful for checking the mathematics during development.

The [measured CPU implementation](research/pytorch.md) isolates assembly as a registered operation. A small C++17 loop accepts normalized segment coordinates, directions, dimensions and sparse basis data and fills a tensor owned by PyTorch. The operator handles ordinary free-space wires. The rest of the calculation, including loads, is shared. Select the ordinary tensor implementation for supported configurations where acceleration does not apply. Reject unsupported physics explicitly. The experimental `torch-op` selector requests acceleration where available. It uses the tensor implementation outside the extension domain. Expose the actual dispatch in the future public contract.

A kernel must declare its domain, shapes, dtypes, memory and mutation rules. Supply a shape implementation for tracing, a checked reference expression, numerical and registration tests, and an explicit derivative contract. The experimental backward operation recomputes blocks using the tensor formulas. It gives first derivatives with much less retained data, at additional runtime cost. Do not infer support for higher derivatives or arbitrary batching from a successful first-order test. Keep unsupported transformations explicit. Reuse tensor operations and the same testing interface for any later CPU or device-specific kernels.

The integration decision follows a like-for-like timing. On an irregular 1,024-segment array, the same fill loop with four workers and one solve thread took 93.74 ms through currents in the direct C++ and NumPy program and 95.25 ms in PyTorch. The narrower interface preserves differentiation and reuse without maintaining a parallel native solver. A genuinely constrained deployment such as a cold executable per tiny deck or a host without Python warrants a separate test. Keep the optimized C interface private until an embedding requirement and a supported ownership model are clear.

### What a caller sees

These calls work in the research tree with the extension built. A request for a new field grid can use the solved terminal columns. Changes to terminal amplitudes do not trigger new electromagnetic solves.

```python
import torch
from experiments.reference.deck import parse
from experiments.reference.models import MODELS
from experiments.tensor.responses import Responses
from experiments.tensor.torch_op import cpu_plan

model = parse((MODELS / "phased.nec").read_text(), "free")
responses = Responses(cpu_plan(model))
look = responses.observe([torch.pi / 2], [0.0])
drives = torch.tensor([[1, 1], [1, 1j], [1, -1]], dtype=torch.complex128)
solutions = responses.solve(drives)
e_theta, e_phi, gain_dbi = look(solutions)
```

The production version should expose preparation, LU and observation objects independently so that the caller can decide which to retain. Once a caller requests derivatives, a cached tensor must remain consistent with the parameter values and the current computation graph. Never reuse a detached factor across an edit to a differentiable input. A fixed antenna can be prepared once for drive-only derivatives. A change to a wire position that enters the operator needs a new graph, or an explicit adjoint that accounts for the affected entries.

For batches, keep a Python process resident for multiple jobs, with explicit limits on threads and workspace. Preserve an ordinary one-job invocation for existing scripts and account for import latency in its timing. Keep byte-level compatibility separate from tensor semantics. [The report path](research/compatibility.md) can already take `plan_factory=cpu_plan`. The proposed ordered interpreter would execute the same plans for each committed request and emit the selected dialect in order.

## Numerical modes

Only compatibility work and its diagnostics are active. Design mode is deferred until the release criteria are met.

1. **Compatibility.** Use documented segmentation, extended-kernel selection, constants, quadrature and ground branches of a named target. Keep signed input, original observation order and selected report precision. Produce structured warnings alongside any legacy text.
2. **Design.** Give continuous parameters a declared domain. Hold topology fixed. Remove or control nonsmooth distance switches and make quadrature error explicit. Supply vector–Jacobian products for the assembly and observations. Recheck candidates in the intended compatibility profile.
3. **Diagnostic.** Expose intermediate arrays, timings, energy and refinement checks. Use the independent ground integral and selected analytic or measured examples to separate agreement from accuracy.

The modes may share kernels. A change to a physical approximation must leave a record and change the identity of the electrical state. Handle undefined gains, singular loads and exact nulls as typed conditions.

## Resource policy

A dense complex128 matrix costs 16N² bytes before factors and scratch. At 4,096 unknowns this is 256 MiB. At 16,384 it is 4 GiB. Estimate memory before dispatch, cap the number of concurrent frequencies and avoid nested BLAS and matrix-fill thread pools. Permit in-place factorization when no concurrent caller needs the original. Stream observations in tiles. A gradient implementation can recompute Jacobian contractions on tiles and use conjugate-transpose solves with the forward factors.

Start with measured CPU dispatch by geometry family, size and requested outputs. In the [59-case timing study](research/speed.md), four-thread PyTorch won four jobs through currents and 55 with full patterns. Where equal separations are guaranteed, use that identity for the bare interactions only. A straight horizontal wire above a uniform plane preserves the identity for its ground image. A tilted wire generally does not. Reevaluate thresholds per supported machine. A future GPU backend must keep the complete solve and its repeated queries resident to justify transfers and compilation. Compare against the optimized CPU plus reuse. A future large-problem path needs a demonstrated preconditioner and an error-controlled fast matrix application. [Measurements and caveats](research/performance.md)

## What we would postpone

An optimizing compiler, a new persistent cache format, multi-machine distribution, simulation services, a generalized CAD language and hardware-specific public APIs can wait. The existing NEC-2 file protocols remain in scope. Resolve the remaining target conflicts and document implementation provenance before a release. See the [roadmap](ROADMAP.md).
