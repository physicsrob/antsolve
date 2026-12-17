# Architecture of the NEC-2 simulation backend

**Use one numerical core behind an ordered NEC job interpreter and a typed solver API.** Stabilize both interfaces, the data model and full NEC-2 compatibility before adding new physics or features. The engine has no user interface. The typed design below is a proposal wherever the research tree has no implementation.

## Decisions from the compatibility study

| Decision | Evidence and consequence |
| --- | --- |
| Choose the grammar per input, and the report dialect independently. | [One column](compatibility/lineage/README.md) can change the segment count by a factor of ten. Preserve original bytes, line numbers and field positions. Distinguish fixed I3, fixed I3 with blank-as-zero, Sun-4 I4 geometry and the free parser. Record any adaptation. |
| Version each comparison target. | The [historical builds](compatibility/fortran/README.md) disagree on patches, capacity, error channels and some file effects. Use the 1981 manuals for intent and qualified NEC2DX runs for the default executable comparison. Name each divergence and its resolution. The current numerical constants still follow the PyNEC study. |
| Interpret a program, including state changes that print nothing. | [Source and load groups can remain pending](compatibility/sequences/README.md). Track the current group, restart point, pending drives and loads, active operator, solved state, field requests and print selections separately. Model a job boundary and a process boundary separately because the grid and numerical Green's function files can outlive a job. |
| Keep the solver unaware of card order. | The [execution stream](compatibility/program.py) carries the effective state and separate decisions to announce a frequency, rebuild an operator, solve and project a field. Source-only changes reuse assembly. The current [backend](compatibility/backend.py) still factors inside each solve. Results and report events are different objects. |
| Validate capabilities before committing output. | Reject an unverified connection, source or ground model with the line number. Retain raw values and reportable failures. The current batch path resolves the whole file, buffers output and opens a new destination only after rendering. A future streaming path needs equivalent all-or-nothing handling. |
| Test the output independently. | Keep the [report reader](compatibility/reports.py), native execution and candidate writer separate. Compare job identity, control echoes, topology, units, sample order and layout first. Evaluate printed values, application projections, diagnostics and external files independently. |
| Separate backward compatibility from physical validity. | Preserve known anomalies. The [physics log](compatibility/validation/log.md) defines later experiments against theory, invariants and measurements. No replacement kernel is enabled. |

The runnable path accepts a subset of wire jobs. A record currently retains its text and line, decoded numbers and the full original file. Full field spans, round-trip editing, durable factor objects, patch and network execution, Green's function reuse, structured diagnostics and an exhaustive error contract remain design work. A report layout match alone is insufficient. See the [current evidence](compatibility/README.md) and [release criteria](ROADMAP.md).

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
| Geometry | Expanded SI endpoints, element order, segment tags and local indices, connection graph, junction orientations, symmetries | Until topology or physical geometry changes |
| Electrical state | Frequency in Hz, normalized lengths and radii, sparse A/B/C maps, image conventions, ground data, load response | Per frequency and formulation |
| Operator | Tested field map M, basis, source injection and current reconstruction maps | Reusable for new source amplitudes and independent right-hand sides |
| Factorization | LU plus pivots or a preconditioner, numerical diagnostics, memory placement | Tied to operator identity, scalar type and device |
| Solution | Source metadata, coefficients, physical currents, per-port power and impedances | Can service additional observations |
| Observation | Requested directions or points, fields, accepted power, normalization, units and warnings | Bound to solution and measurement conventions |
| Report | Projection of execution events and their results into a selected format | Streaming, deterministic order, no solver state |

Choose the input and output dialects independently. One fixed-width reader scales the literal `3` differently in geometry and control fields. The measured C++ reader can silently reinterpret a fixed record. A leading zero in the coordinate fields changed every current row as text without changing a single value. Reuse the numerical state across print styles and test the writers against unrounded data.

**Ordering and reuse are different concerns.** Emit every requested event even when two events refer to the same numerical solution. Parallel frequencies can complete out of order. Keep a bounded reorder buffer and apply backpressure. Isolate per-job scratch space. No process-global geometry, device, print state or mutable solver instance.

### The compatibility layer

Keep a lexical record of original signs, field widths, blanks and raw numbers before interpreting defaults. Card groups have replacement, accumulation and termination semantics. Implement a state machine with explicit commit points for geometry, excitation, networks, loads and pending observation requests. Resolve tag-relative references only after the relevant geometry is finalized. Diagnostics should point back to the source line and expanded segment. Distinguish an unsupported card from an invalid card. Reject an unsupported dependent job before producing plausible partial output.

Define a compatibility profile as a versioned combination of input grammar, execution rules, physical constants, historical kernel choices, solver tolerances and report dialect. A Fortran profile requires evidence from a pinned Fortran build. A PyNEC parity test cannot establish it. Preserve interpretable quirks under named profiles. Do not silently copy all quirks of the first available reference. The [execution and endpoint experiments](research/compatibility.md) demonstrate why. The probe found a near-connection rule that changes under a rigid rotation. Retain both the supplied endpoints and the resolved coordinates. Record every displacement and any pair that satisfies only one segment’s threshold. Resolve the graph before looking up a cached operator.

### The numerical core

Represent basis maps sparsely and geometry in contiguous arrays. For a wire solve, the electrical state exposes functions to inject impressed voltages, form tested-field blocks, project coefficients to physical currents and evaluate complex fields. This also defines the reverse operations needed for gradients. See the [equations](research/numerics.md).

- Build dense blocks by partitioning observer rows, evaluating constant, sine and cosine source fields together and applying the sparse source support. Select specialized kernels outside the innermost loops. Keep a slow path for unusual ends, high valence or unsupported vector shapes.
- Use double precision geometry and complex128 as the default. Ship pivoted general complex LU first. Retain matrix norm, condition estimate, residual and an estimate of numerical quality. A successful factorization alone says little about physical validity.
- Keep source and measurement maps explicit. Return both the expansion coefficients and physical center currents where requested. Expose port admittance and impedance with stated termination and reference assumptions. Avoid explicit inverses when linear solves suffice.
- Keep the expert operator interface small. It needs block evaluation, application, conjugate-transpose application and access to the preconditioner or factors. A matrix export is optional and includes orientation, units and normalization. This supports dense, structured or iterative implementations.
- Represent surfaces as separate element and testing families, including wire–patch coupling in **both** directions, new junction constraints and reconstruction maps. The operator contract must allow the coefficient count and observation count to differ.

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
| Frequency, medium, ground model or kernel | Physical geometry and connectivity if still valid | Electrical basis, loads, operator, factors, source normalization |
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

An optimizing compiler, persistent factor files, multi-machine distribution, simulation services, a generalized CAD language and hardware-specific public APIs can wait. Resolve the remaining profile conflicts and reader requirements against the published coverage matrix. The other precondition for product development is a source-provenance and licensing decision. [Roadmap](ROADMAP.md)
