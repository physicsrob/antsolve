# One interface for two antenna solvers

**Choose the solver once. Keep the antenna, excitation and measurement code the same.** Both solvers should eventually handle the same decks and Python designs. NEC-2 remains available for historical reproduction. The second solver has to demonstrate better accuracy and stability on independent tests.

The [working prototype](../experiments/solvers/README.md) lives in the checkout. The installed [deck](backend.md) and [wire](design.md) APIs still use NEC-2. The examples below run from the repository root.

## Change one choice

```python
from pathlib import Path
from experiments.solvers import NEC2, Galerkin

deck = Path("benchmarks/models/half.nec").read_bytes()
for solver in (NEC2(), Galerkin()):
    run = solver.simulate(deck)
    result, = run.results
    print(run.solver, result.impedances[0])
```

The 21-segment dipole gives 84.816 + j48.009 Ω with NEC-2 and 84.873 + j48.908 Ω with the experimental Galerkin calculation. Both return the source at segment 11 and the same 3,660 observation directions. The [experiment](../experiments/galerkin/README.md) uses the reduced wire kernel and sinusoidal currents. The name `Galerkin` identifies this control during research. The final formulation remains open.

For a design, describe the physical conductors directly. This example uses the [doublet with a two-wire feeder](../compatibility/validation/evidence/doublet.nec). The two runs of wire reach the arms at separate points. The voltage rise spans the 50 mm between the shack terminals. Both solvers can find current on either conductor without an imposed differential-current constraint.

```python
import torch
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

The Galerkin prototype supports unloaded wires in free space, with one common radius. To optimize the radius, use one shared PyTorch scalar for all the wires. NEC-2 also accepts different radii. The [replay and limitations](../experiments/solvers/README.md) detail which deck features run today.

## Caller contract

| Operation | What the caller receives |
| --- | --- |
| `solver.simulate(data, …)` | One complete ordered run, including `actions`, `results`, `saves`, lazy `listing`, `render` and `artifacts`. Input dialect and report layout stay independent of solver choice. |
| `solver.execute(program, …)` | Stream the actions of an existing `necneo.parse_program` result. Run the same program through both solvers without parsing twice. Each execution has independent state. |
| `solver.solve(wires, source, …)` | A bound design solution with PyTorch impedance, feed current, accepted power, segment currents, complex far field and gain. Each measurement retains the frequency shape. Field measurements append the broadcast direction shape. |

Keep these operations distinct. A deck is a program with card order, several possible jobs and file effects. A Python design includes live dimensions and joint identity. Translating a design through text loses the gradient graph. Translating a program into a single wire layout loses its schedule. Solver choice is independent of input choice.

Leave existing top-level calls unchanged. Keep one explicit solver on a run, its streamed actions and each design result. An unsupported combination must fail by name, with card context on a deck. Validate the scheduled features before the first calculation. Numerical errors may still occur later. Never silently switch methods, move a feed or modify a bend.

## Where the formulations meet

```text
deck  →  parse once  →  jobs and scheduled actions  ┐
                                                   ├─→ prepare → excite → bound response
Python wires + voltage  →  live physical layout ────┘       ↑                    │
                                       fixed cuts ─────────┘                    │
                                           deck tables or tensor measurements ←─┘
```

The small [wire contract](../experiments/solvers/problem.py) is internal. The solver receives live points and radii in metres, oriented legs connecting those points, sampling instructions and frequency in Hz. Voltage drives are specified independently. The caller never supplies basis functions or current coefficients.

1. **Prepare** a structure for one frequency and fixed discretization. The solver owns its unknowns, basis, field operators, numerical integration and reusable factors. A solver may batch frequencies internally.
2. **Excite** the prepared structure with one or more applied voltages. Keep the solution bound to that exact geometry and excitation. A new voltage can reuse a preparation. It needs a new response.
3. **Measure** the response at the requested locations. The solver supplies port currents, oriented wire currents, line charge, complex far fields and near fields. The adapters handle units, ordering, requested grids, summaries and presentation. New directions reuse the response. Measurements cannot be projected on another geometry by accident.

Keep this boundary independent of the size and ordering of the matrix. A [test with a different basis](../tests/test_solver_basis.py) solves for 20 joint currents and supplies 21 segment samples. The deck and design adapters consume the result unchanged. Even when two methods happen to use the same basis, a vector of coefficients is private to its solver.

### Three meanings of a segment

| Question | Rule |
| --- | --- |
| What was specified? | Resolve endpoints, connections, orientation, tags and addresses once. Preserve shared point identity in Python and the interpreter's connections after `GE` in a deck. |
| Where is a quantity requested? | Keep the original centers for current and charge rows. Resolve an ordinary voltage on segment 11 of 21 into the oriented interval from 10/21 to 11/21 along the wire. The interval moves with the wire. |
| Where does the calculation need resolution? | The internal mesh can place several pieces inside an input interval. Reconstruct samples at their original coordinates. An even split places a center on a boundary. For the two continuous sinusoidal calculations, evaluate both traces there and take their mean. |

An explicit Python mesh remains fixed. Mesh selection operates separately from the solve. A geometry optimization uses fresh live dimensions and the same fractional cuts. The prototype's `subdivisions` option is an experimental control for testing these distinctions. It never searches for a mesh.

### Ports and power

Use a source current that accounts for the work done by the applied field. For a uniform voltage over a length L, a piece of length ℓ receives the fraction ℓ/L of the voltage. Apply those same fractions to the currents when recovering the port current. NEC-2 samples each driven piece at its center. The integrated calculation uses the mean over each piece. An arithmetic mean across unequal lengths would change the measurement.

Report `Z = V / I` and signed average power `½ Re(V I*)` with peak phasors. Sum over driven ports. For a circuit, distinguish wire current from total source current including the network. Use the same accepted power for gain normalization. Keep a separate integral of far-field power available for conservation checks. Subtracting losses from accepted power cannot test energy balance independently.

## Extending the contract

The free-space experiment establishes how to transfer a physical request and receive a measurement. Its wire-only types cover a subset of the eventual contract. Grow the contract from tested requests on both methods. Keep unsupported cases visible in the [replay](../experiments/solvers/replay.csv).

| Boundary | Shared meaning | Formulation-specific work |
| --- | --- | --- |
| Wire, patch and mixed geometry | Resolved nodes, dimensions, oriented surfaces, contacts, original segment and patch addresses | Choose basis functions and mesh, enforce junction conditions, recover current samples in A or surface densities in A/m. A sharp input bend stays sharp unless the user changes the geometry. |
| Material, load and ground | Electrical environment and original attachment locations. Distinguish a lumped element from impedance per metre. | Apply the load once or integrate its distributed value. Compute ground interactions, losses and field projections with the selected method. |
| Sources and external circuits | Peak phasors, polarity, drive support, incident wave, physical network terminals and requested observations | Apply the excitation and recover the corresponding terminal currents. Reuse those same operations to obtain the terminal admittance matrix. Circuit equations operate on that matrix. An explicit pair of conductors still radiates as part of the structure. |
| Near fields and patterns | Coordinates, grid order, complex components, units and normalization | Evaluate the fields of the actual solution. Expose any method-specific constants used for wavelength, power and angle conversion. |
| History and files | Input dialect, ordered triggers, restarts, print selections, file lifetimes and output layout | Factorization and saved numerical state belong to their producing solver. A native NEC-2 save is usable only by a method that understands its factors and conventions. |

**Reuse stays local to a run.** The interpreter controls when an execution needs new factors, new currents or only another observation. The solver can rebuild when reuse would be invalid. Carry changes in geometry, mesh, medium, frequency, loading and numerical options into the preparation's lifetime. A new job can inherit an explicitly saved file. An unrelated run cannot inherit the factors. A save must work without a fictitious source.

**Keep numerical controls explicit.** Historical kernel choices such as `EK` and `KH` need a documented interpretation on the second method. Report an unsupported request if its meaning cannot be preserved. Treat solver choice separately from fixed-column versus free-field input and from the selected listing format.

## Moving into the package

The prototype delegates unmodified NEC-2 calls to the installed implementation. This keeps the existing compatibility path usable throughout the experiment. The [replay](../experiments/solvers/replay.py) also runs the NEC-2 formulation through the shared wire code on the original cuts. Its 66 supported runs match the historical executor's untimed listings and output files. The smaller wire executor, output labeling and native wrappers are scaffolding. Production should have one scheduler, one result type per input route and one writer.

1. Extract the preparation, excitation and projection operations from the [existing executor](../necneo/backend.py) and [design solution](../necneo/design/solver.py). Keep the [interpreter](../necneo/program.py), [writer](../necneo/writer.py) and [file adapter](../necneo/files.py) in place. Pass solver metadata to the writer explicitly. Keep `wire_plan` as a low-level NEC-2 API for callers that explicitly need NEC coefficients.
2. Move [diagnostics](../necneo/design/diagnostics.py) onto bound physical field measurements and explicit normalization constants. They currently read private NEC-2 state. Run a single diagnostics suite on both solvers, including source power, a full sphere and passive local regions.
3. Verify that unchanged NEC-2 calls preserve the [development baseline](../compatibility/acceptance/check.md). Keep the [independent qualification](qualification.md) separate. For every capability, compare the two input routes within a solver and compare reused calculations to fresh ones.
4. Extend the second method one physical capability at a time. An ordinary loaded dipole is the next useful test. Split the loaded interval and verify the same total lumped impedance, then repeat for distributed loading and conductor loss. This exercises the new boundary without deciding the final wire equation.

The [physics log](../compatibility/validation/log.md) tracks how to assess improvements. Compare cost at comparable accuracy, convergence under independent mesh changes, local conservation and derivatives. A method switch should never be required just to read a deck or use the design API.
