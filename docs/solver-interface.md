# One interface for two antenna solvers

**Choose the solver once. Keep the antenna, excitation and measurement code the same.** Both solvers handle the [same 87 reference programs](../experiments/solvers/coverage.md) and the same physical wire designs in the tests. NEC-2 remains available for historical reproduction. The second solver has to demonstrate better accuracy and stability on independent tests.

Import the methods from `necneo`. The default [deck](backend.md) and [wire](design.md) entry points use NEC-2. Both methods share their result types, scheduler, writer and design diagnostics. The dipole example uses one of the decks in the source archive. Run it from that directory. The Python design is self-contained.

## Change one choice

```python
from pathlib import Path
from necneo import NEC2, Galerkin

deck = Path("benchmarks/models/half.nec").read_bytes()
for solver in (NEC2(), Galerkin()):
    run = solver.simulate(deck)
    result, = run.results
    print(run.solver, result.impedances[0])
```

The 21-segment dipole gives 84.816 + j48.009 Ω with NEC-2 and 84.873 + j48.908 Ω with the experimental Galerkin calculation. Both return the source at segment 11 and the same 3,660 observation directions. The [wire experiment](../experiments/galerkin/README.md) uses the reduced wire kernel and sinusoidal currents on this example. The method remains experimental. This example compares outputs on one given mesh.

For a design, describe the physical conductors directly. This example uses the [doublet with a two-wire feeder](../compatibility/validation/evidence/doublet.nec). The two runs of wire reach the arms at separate points. The voltage rise spans the 50 mm between the shack terminals. Both solvers can find current on either conductor without an imposed differential-current constraint.

```python
import torch
from necneo import NEC2, Galerkin
from necneo.design import Point, Voltage, mesh_for, wire

def doublet(arm):
    a, b = Point(0, -0.025, 1), Point(0, 0.025, 1)
    left, right = Point(0, -0.025, 15), Point(0, 0.025, 15)
    wires = {
        "left": wire(left, Point(-arm, -0.025, 15), radius=0.001),
        "right": wire(right, Point(arm, 0.025, 15), radius=0.001),
        "line_a": wire(a, left, radius=0.001),
        "line_b": wire(b, right, radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)

mesh = mesh_for(*doublet(10.0), max_length_m=2.0)
for solver in (NEC2(), Galerkin()):
    length = torch.tensor(10.0, dtype=torch.float64, requires_grad=True)
    station = solver.solve(*doublet(length), mesh=mesh, frequency_hz=7.1e6)
    slope, = torch.autograd.grad(station.impedance_ohm.imag, length)
    print(station.solver, station.impedance_ohm.item(), slope.item())
```

The derivative is in ohms per metre of common arm length on these cuts. This deliberately coarse example tests the interface. At this resolution NEC-2 predicts approximately 162% as much radiated power as accepted power. The Galerkin result is close to 100%, yet [local flux tests](../experiments/galerkin/flux.md) still show a large discrepancy. Neither result establishes the physical impedance of a built antenna.

Both methods handle [series components](../experiments/solvers/loading.md) in free space, over a perfectly conducting plane or over [homogeneous soil](../experiments/solvers/ground.md). The arms and feeder can have [different trainable radii](../experiments/solvers/radii.md). When the radii at the two source terminals differ or have independent derivatives, specify the voltage span's own radius. Keep the same mesh during a geometry step.

## Choose how Galerkin integrates the field

When two conductors run close together, a small change in their relative position can put the field peak between quadrature points. This matters when you use a gradient to decide which way to move a wire. On a [sliding pair of wires](../experiments/integration/README.md), the default Galerkin method gets the sign of that gradient wrong.

Use `solver = Galerkin(integration="edges")` to try the [analytical method](../experiments/integration/paths.md) in either Python example above. It integrates parallel segments from their endpoints where practical. At bends it integrates all four boundary terms analytically and samples the interior near the two wires' closest approach. A change of integration method leaves the feed, mesh, trial currents, loads and requested measurements in place.

* `Galerkin()` and `Galerkin(integration="field")` select the same field integration and label results `galerkin`. This is also the behavior of `--solver galerkin`.
* `Galerkin(integration="edges")` labels results `galerkin_edges`. It uses separate [saved factors](../experiments/solvers/checkpoints.md). Supply the same integration setting and subdivisions on restart.
* Keep the topology and segmentation fixed when differentiating. The analytical method uses a fast first derivative for an ordinary backward pass. It differentiates the full integral for curvature, which can use more memory. Derivatives at branch tangencies or changes of connectivity are outside these checks.

The evidence covers integration accuracy on a fixed mesh. Always check the effect of refining the mesh independently.

## Caller contract

| Operation | What the caller receives |
| --- | --- |
| `solver.simulate(data, …)` | One complete ordered run, including `actions`, `results`, `saves`, lazy `listing`, `render` and `artifacts`. Input dialect and report layout stay independent of solver choice. |
| `solver.execute(program, …)` | Stream the actions of an existing `necneo.parse_program` result. Run the same program through both solvers without parsing twice. Each execution has independent state. |
| `solver.read_green(data, …)` | Decode a [saved system](../experiments/solvers/checkpoints.md) for the same method. Pass the result as `green=` to `simulate` or `parse_program`. |
| `solver.solve(wires, source, …)` | A bound `necneo.design.Solution` with PyTorch impedance, feed current, accepted power, load loss, segment currents, complex far field and gain. Each measurement retains the frequency shape. Field measurements append the broadcast direction shape. |

Keep these operations distinct. A deck is a program with card order, several possible jobs and file effects. A Python design includes live dimensions and joint identity. Translating a design through text loses the gradient graph. Translating a program into a single wire layout loses its schedule. Solver choice is independent of input choice.

A run, each streamed action and a design solution expose `solver` and `subdivisions`. The writer checks these against all actions, even when rendering a different layout after serialization. An unsupported combination must fail by name, with card context on a deck. Validate the scheduled features before the first calculation. Numerical errors may still occur later. Never silently switch methods, move a feed or modify a bend.

## Where the formulations meet

```text
deck  →  parse once  →  jobs and scheduled actions  ┐
                                                   ├─→ prepare → excite → bound response
Python wires + voltage  →  live physical layout ────┘       ↑                    │
                                       fixed cuts ─────────┘                    │
                                           deck tables or tensor measurements ←─┘
```

The [numerical contract](../necneo/solvers/problem.py) is internal. The solver receives live points and radii in metres, oriented legs connecting those points, sampling instructions, fixed conditions and frequency in Hz. Conditions include the original load intervals, patches and their wire contacts, ground and numerical controls. The drive can change after preparation. The caller never supplies basis functions or current coefficients.

1. **Prepare** a structure for one frequency and fixed discretization. The solver owns its unknowns, basis, field operators, numerical integration and reusable factors. A solver may batch frequencies internally.
2. **Excite** the prepared structure with applied voltages, a discontinuity source or an incident field. The [circuit solver](../experiments/solvers/circuits.md) uses the selected method's responses to terminal voltages. Keep the solution bound to that exact geometry and excitation. A new voltage can reuse a preparation. It needs a new response.
3. **Measure** the response at the requested locations. The solver supplies port currents, oriented wire currents, line charge, surface currents, dissipated load power, complex far fields and near fields. The adapters handle units, ordering, requested grids, summaries and presentation. New directions reuse the response. Measurements cannot be projected on another geometry by accident.

Keep this boundary independent of the size and ordering of the matrix. A [test with a different basis](../tests/test_solver_basis.py) solves for 20 joint currents and supplies 21 segment samples. The deck and design adapters consume the result unchanged. The fixture reuses one factorization across two drives and a pattern request. It has no saved file format, so a deck requesting `WG` fails before assembly. This is an internal test of the boundary. The two supported methods are NEC-2 and Galerkin.

### Three meanings of a segment

| Question | Rule |
| --- | --- |
| What was specified? | Resolve endpoints, connections, orientation, tags and addresses once. Preserve shared point identity in Python and the interpreter's connections after `GE` in a deck. |
| Where is a quantity requested? | Keep the original centers for current and charge rows. Resolve an ordinary voltage on segment 11 of 21 into the oriented interval from 10/21 to 11/21 along the wire. The interval moves with the wire. |
| Where does the calculation need resolution? | The internal mesh can place several pieces inside an input interval. Reconstruct samples at their original coordinates. An even split places a center on a boundary. For the two continuous sinusoidal calculations, evaluate both traces there and take their mean. |

An explicit Python mesh remains fixed. Mesh selection operates separately from the solve. A geometry optimization uses fresh live dimensions and the same fractional cuts. The `subdivisions` option increases the number of internal pieces per reported segment, independent of [mesh selection](meshing.md). It never searches for a mesh. The [crossed-dipole example](../experiments/solvers/coverage.md#changing-the-numerical-cuts) shows why both methods can reject a particular split.

### Ports and power

Use a source current that accounts for the work done by the applied field. For a uniform voltage over a length L, a piece of length ℓ receives the fraction ℓ/L of the voltage. Apply those same fractions to the currents when recovering the port current. NEC-2 samples each driven piece at its center. The integrated calculation uses the mean over each piece. An arithmetic mean across unequal lengths would change the measurement.

Report `Z = V / I` and signed average power `½ Re(V I*)` with peak phasors. Sum over driven ports. For a circuit, distinguish wire current from total source current including the network. Use the same accepted power for gain normalization. Keep a separate integral of far-field power available for conservation checks. Subtracting losses from accepted power cannot test energy balance independently.

A [series load](../experiments/solvers/loading.md#one-load-per-selected-interval) uses the same voltage and current weights. The impedance acts once across its original span. A resistance R dissipates ½ R |I|². Subdivision changes how that current is evaluated. It cannot multiply the number of physical resistors.

### Shared measurements and mesh checks

Both solvers bind their fields and normalization constants to the same [design solution](../necneo/design/solver.py). The [diagnostics](../necneo/design/diagnostics.py) ask that solution for physical measurements, without accessing a basis or LU factors.

* `power_balance(station)` integrates the far field at two quadrature orders. Its residual is integrated radiation plus load loss minus accepted power. Integrate over the whole sphere in free space and over the upper hemisphere for a perfectly conducting plane. With finite soil this calculation refuses a balance because the power entering the ground is unknown.
* `surface_ring` samples the local fields on a passive section of a wire. Choose an unloaded leg and a physical distance from its first endpoint. A local discrepancy can persist after total radiated power agrees.
* `mesh_change` compares two solutions from the same method, physical layout, loads, excitation, frequencies and ground. It reports signed changes including impedance, gain and load loss. To compare methods directly, inspect their measurements separately.

The [tuning test](../tests/test_solver_optimization.py) adjusts a dipole's length at 299.792458 MHz with the feed width fixed. Both methods reached |X| below 10⁻⁷ Ω in three Newton steps using PyTorch derivatives on 21 segments. Each geometry was then solved unchanged with 42 segments.

| Method | Tuned length, m | Reactance on 42 segments, Ω |
| --- | ---: | ---: |
| NEC-2 | 0.4744365 | +1.1571 |
| Galerkin | 0.4740052 | +0.7334 |

Convergence of the optimizer says how well it solved the problem on the chosen mesh. Keep mesh selection and the final check outside the geometry update.

From the research checkout, run `python -m experiments.solvers.study`. The [Yagi optimization](../examples/optimize_yagi.py) is also available in the source distribution. The [loaded dipole study](../experiments/solvers/study.py) passes `solve=method.solve` and the physical loads to [mesh selection](../experiments/meshing/README.md). It binds that same method to the length search. Each new geometry gets a fresh resistor between its own drive endpoints. A 47-interval mesh then tests both selected lengths with both methods. The [results](solver-architecture-review.md#optimizing-geometry) include a missed NEC-2 stability target.

## What is shared

The [capability audit](../experiments/solvers/coverage.md) compares the actual deck products against the installed interpreter's [supported input scope](backend.md#current-scope). Its checks include ordinary wire models, mixed structures, circuits, incident waves, plot files and restarts.

| Boundary | Shared meaning | Formulation-specific work |
| --- | --- | --- |
| Wire, patch and mixed geometry | Resolved nodes, dimensions, oriented surfaces, contacts, original segment and patch addresses | Choose basis functions and mesh, enforce junction conditions, recover current samples in A or surface densities in A/m. A sharp input bend stays sharp unless the user changes the geometry. |
| Material, load and ground | Electrical environment and original attachment locations. Distinguish a lumped element from impedance per metre. | Apply the load once or integrate its distributed value. Compute ground interactions, losses and field projections with the selected method. |
| Sources and external circuits | Peak phasors, polarity, drive support, incident wave, physical network terminals and requested observations | Apply the excitation and recover the corresponding terminal currents. Reuse those same operations to obtain the terminal admittance matrix. Circuit equations operate on that matrix. An explicit pair of conductors still radiates as part of the structure. |
| Near fields and patterns | Coordinates, grid order, complex components, units and normalization | Evaluate the fields of the actual solution. Expose any method-specific constants used for wavelength, power and angle conversion. |
| History and files | Input dialect, ordered triggers, restarts, print selections, file lifetimes and output layout | Factorization and saved numerical state belong to their producing solver. A native NEC-2 save is usable only by a method that understands its factors and conventions. |

**Reuse stays local to a run.** The interpreter controls when an execution needs new factors, new currents or only another observation. The solver can rebuild when reuse would be invalid. Carry changes in geometry, mesh, medium, frequency, loading and numerical options into the preparation's lifetime. A new job can inherit an explicitly saved file. An unrelated run cannot inherit the factors. A save must work without a fictitious source.

**Keep numerical controls explicit.** Both methods honor [`EK` and an explicit `KH`](../experiments/solvers/controls.md). Omission of `KH` selects a one-wavelength cutoff for NEC-2 and full integration for Galerkin. Input dialect, solver choice and report layout are independent.

## Package boundary and evidence

The installed [scheduler](../necneo/backend.py) controls preparation, excitation and observation reuse. The [historical adapter](../necneo/system.py) and [shared wire adapter](../necneo/solvers/deck.py) supply the method-specific operations. Both produce `necneo.Run` and its normal result records. The [writer](../necneo/writer.py) labels Galerkin and refined calculations. Unmodified NEC-2 calls keep their historical headings. The [interpreter](../necneo/program.py), [file adapter](../necneo/files.py) and low-level NEC-2 `wire_plan` remain in place.

On the [113-case replay](../experiments/solvers/README.md#replay-on-existing-inputs) the shared collocation adapter reproduces all untimed NEC-2 listings and output files with the historical executor bypassed. Galerkin completes all 113 programs. Each of its 274 scheduled actions agrees with a fresh solve of the same method. The [87-case capability audit](../experiments/solvers/coverage.md) overlaps with this replay and checks a wider range of output products. [Historical regression](../compatibility/acceptance/check.md) and [independent qualification](qualification.md) answer different questions.

Both methods implement the tested categories. A [native saved system](ngf.md) still requires unrefined NEC-2. Experimental [checkpoints](../experiments/solvers/checkpoints.md) contain method-specific factors. The installed package keeps its NEC-2 default. The [drive reversal](../experiments/solvers/discontinuity.md), [wire-to-surface junction](../experiments/solvers/surfaces.md) and [passive bend](../experiments/galerkin/flux.md) checks show why supporting the same inputs cannot establish which method gives a better physical prediction.

The [architecture review](solver-architecture-review.md) explains the current module boundaries, validation and costs. Regenerate version 1 Galerkin saves with `WG` before using them in this revision. Both NEC-2 formats are unchanged. The [physics log](../compatibility/validation/log.md) tracks how to assess improvements. Compare cost at comparable accuracy, convergence under independent mesh changes, local conservation and derivatives.
