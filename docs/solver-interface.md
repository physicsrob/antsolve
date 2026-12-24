# One interface for two antenna solvers

**Both NEC-2 decks and Python wire designs use the default solver.** Choose compatibility mode to reproduce a historical NEC-2 calculation. Both solvers handle the [same 87 reference programs](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md) and the same wire designs in the tests.

`antsolve.simulate`, `antsolve.execute`, `antsolve.read_green` and `antsolve.design.solve` are bound to `DefaultSolver()`. The four corresponding historical functions are available from `antsolve.compat`. The separate `antsolve.design.optimize_mesh` step uses the same default solver. Pass `solve=antsolve.compat.solve` for a mesh study in compatibility mode.

| Calculation | Python | Command line | Result ID |
| --- | --- | --- | --- |
| Default solver | `DefaultSolver()` | Omit the flag or use `--solver default` | `"default"` |
| NEC-2 compatibility solver | `NEC2()` | `--compat` or `--solver nec2` | `"nec2"` |

Earlier scripts using `Galerkin()` or `--solver galerkin` still select the default solver.

For [round conductors, several feeds and detached dielectrics](assemblies.md),
Antsolve also offers `prepare_surfaces` and `solve_surfaces` in Python.
One calculation can combine smooth tubes with [thin insulation](insulated-doublet.md),
[branched conductors](tube-junctions.md), [rods on metal sheets](bond.md)
and [dielectric bodies](dielectrics.md) in air. Specify [touching slabs](material-interfaces.md)
as one finite object or use a layered ground for laterally infinite
materials. The [feeder guide](feeder-site.md) covers currents on both
wires, reflection and transmitted power. Surface calculations require
a C++17 compiler on first use.

For straight dipoles with [insulation or a physical feed gap](insulation.md),
`DefaultSolver.solve_dipole` uses rotational symmetry. The same symmetry lets
`DefaultSolver.solve_monopole` resolve a [coaxial feed](coaxial-feed.md) on a
disk or conducting plane. Neither axial calculation needs a compiler.
For a [uniform pair of parallel wires](line-parameters.md),
`DefaultSolver.line_parameters` computes differential line parameters with or
without insulation. These Python extensions have no equivalent NEC-2 cards.

## Change one choice

```python
from pathlib import Path
from antsolve import DefaultSolver, NEC2

deck = Path("examples/half.nec").read_bytes()
for solver in (NEC2(), DefaultSolver()):
    run = solver.simulate(deck)
    result, = run.results
    print(run.solver, result.impedances[0])
```

The 21-segment dipole gives 84.816 + j48.009 Ω with NEC-2 and 85.000 + j49.346 Ω with Antsolve. Both report the source at segment 11 and the same 3,660 observation directions. The [independent cylinder solution](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/galerkin/reference.md) gives 85.013 + j49.358 Ω for the same distributed drive.

For a design, describe the physical conductors directly. This example uses the [doublet with a two-wire feeder](../tests/fixtures/free/doublet.nec). The two runs of wire reach the arms at separate points. The voltage rise spans the 50 mm between the shack terminals. Both solvers can find current on either conductor without an imposed differential-current constraint.

```python
import torch
from antsolve import DefaultSolver, NEC2
from antsolve.design import Point, Voltage, mesh_for, wire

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
for solver in (NEC2(), DefaultSolver()):
    length = torch.tensor(10.0, dtype=torch.float64, requires_grad=True)
    station = solver.solve(*doublet(length), mesh=mesh, frequency_hz=7.1e6)
    slope, = torch.autograd.grad(station.impedance_ohm.imag, length)
    print(station.solver, station.impedance_ohm.item(), slope.item())
```

The derivative is in ohms per metre of common arm length on these cuts. NEC-2 gives 202.804 − j918.451 Ω and predicts about 162% as much radiation as accepted power. Antsolve gives 358.132 − j933.300 Ω and balances total power to within 0.000001%. It uses 72 internal intervals for the 25 requested segments. See the [local measurements](#shared-measurements-and-mesh-checks) below.

Use `ground_model="sommerfeld"` with `Soil` for the full half-space
calculation at fixed frequencies. The default `"reflection"` gives the
faster approximation and permits frequency derivatives.
[Ground choices](design.md#which-ground-calculation) are independent of
the solver. A deck specifies them through `GN`.

Both methods handle [series components](series-loads.md) in free space, over a perfectly conducting plane or over [homogeneous soil](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/ground.md). The arms and feeder can have [different trainable radii](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/radii.md). When the radii at the two source terminals differ or have independent derivatives, specify the voltage span's own radius. Keep the same mesh during a geometry step.

## How the default solver integrates the field

The [sliding-wire experiment](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/integration/README.md) showed why the integral matters. A narrow field peak moved between sampling points and reversed an optimization gradient. Analytical boundary terms resolved that problem for the original line model. Antsolve uses those integrals inside a [finite-radius wire calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-equations).

For each pair of wire intervals, use analytical endpoint formulas for parallel wires where they are well conditioned. For close skew pairs retain the boundary and corner terms and resolve the remaining integrals near closest approach. Well separated pairs use low-order tensor quadrature. Add a reciprocal local approximation to the potential on the wire surfaces. Galerkin testing integrates the equation against each current basis function. The default has no distance cutoff.

A requested segment can contain several integration intervals, especially at junctions and bends. The dense solve uses one coefficient per internal wire interval and two per surface patch. Doubling their total roughly quadruples matrix storage and multiplies factorization work by eight. For large wire grids in free space or over a perfect conductor, Antsolve can [assemble the matrix in blocks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#large-wire-grids). This reduces temporary storage while preserving the requested cuts and the wire equation.

Use `DefaultSolver(max_matrix_bytes=512 * 1024**2)` to set a 512 MiB limit on
each main dense matrix. Before assembly the solver accounts for the
actual internal interval count and the selected assembly method. The
full wire calculation alone needs a `3n × 3n` complex128 array for `n`
internal intervals. With block assembly the final wire operator is
`n × n`. By default, a main matrix larger than 2.25 GiB triggers
`antsolve.MatrixSizeWarning` and the solve continues. These numbers describe
one array. Several arrays, previously loaded factors and autograd history
can share the process at the same time. The [deck action budget](backend.md#program-and-results)
limits a separate allocation during parsing.

Keep the topology and segments fixed while differentiating. A first derivative uses the local variation of each integral. Curvature requires the full angular dependence and can need more memory. Changes in connectivity and tangencies to a discontinuous branch can invalidate a derivative. Check mesh convergence separately.

## Saved calculations

Read a saved system with the same method, dialect and subdivisions. Antsolve writes [version 5](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/checkpoints.md#which-file-belongs-to-which-solver) for `GN 2` wire systems without an explicit `KH`. For those systems, rerun `WG` if you have a version 4 save. Other Antsolve systems retain version 4. Rerun the original `WG` job for versions 1–3 of the Galerkin preview. The factors encode an older equation. Choose `antsolve.compat.read_green` or `--compat` for native NEC-2 files and refined NEC-2 version 1 checkpoints. Both NEC-2 formats are unchanged.

## Caller contract

| Operation | What the caller receives |
| --- | --- |
| `solver.simulate(data, …)` | One complete ordered run, including `actions`, `results`, `saves`, lazy `listing`, `render` and `artifacts`. Input dialect and report layout stay independent of solver choice. |
| `solver.execute(program, …)` | Stream the actions of an existing `antsolve.parse_program` result. Run the same program through both solvers without parsing twice. Each execution has independent state. |
| `solver.read_green(data, …)` | Decode a [saved system](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/checkpoints.md) for the same method. Pass the result as `green=` to `simulate` or `parse_program`. |
| `solver.solve(wires, source, …)` | A bound `antsolve.design.Solution` with PyTorch impedance, feed current, accepted power, load loss, segment currents, complex far field and gain. Each measurement retains the frequency shape. Field measurements append the broadcast direction shape. |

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

The [numerical contract](../antsolve/solvers/problem.py) is internal. The solver receives live points and radii in metres, oriented legs connecting those points, sampling instructions, fixed conditions and frequency in Hz. Conditions include the original load intervals, patches and their wire contacts, ground and numerical controls. The drive can change after preparation. The caller never supplies basis functions or current coefficients.

1. **Prepare** a structure for one frequency and fixed discretization. The solver owns its unknowns, basis, field operators, numerical integration and reusable factors. A solver may batch frequencies internally.
2. **Excite** the prepared structure with applied voltages, a discontinuity source or an incident field. The [circuit solver](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/circuits.md) uses the selected method's responses to terminal voltages. Keep the solution bound to that exact geometry and excitation. A new voltage can reuse a preparation. It needs a new response.
3. **Measure** the response at the requested locations. The solver supplies port currents, oriented wire currents, line charge, surface currents, dissipated load power, complex far fields and near fields. The adapters handle units, ordering, requested grids, summaries and presentation. New directions reuse the response. Measurements cannot be projected on another geometry by accident.

Keep this boundary independent of the size and ordering of the matrix. A [test with a different basis](../tests/test_solver_basis.py) solves for 20 joint currents and supplies 21 segment samples. The deck and design adapters consume the result unchanged. The fixture reuses one factorization across two drives and a pattern request. It has no saved file format, so a deck requesting `WG` fails before assembly. This is an internal test of the boundary. The two supported methods are NEC-2 and Galerkin.

### Three meanings of a segment

| Question | Rule |
| --- | --- |
| What was specified? | Resolve endpoints, connections, orientation, tags and addresses once. Preserve shared point identity in Python and the interpreter's connections after `GE` in a deck. |
| Where is a quantity requested? | Keep the original centers for current and charge rows. Resolve an ordinary voltage on segment 11 of 21 into the oriented interval from 10/21 to 11/21 along the wire. The interval moves with the wire. |
| Where does the calculation need resolution? | The internal mesh can place several pieces inside an input interval. Reconstruct samples at their original coordinates. An even split places a center on a boundary. For the two continuous sinusoidal calculations, evaluate both traces there and take their mean. |

An explicit Python mesh fixes the requested cuts. Antsolve also places knots near open ends, turns of at least 45 degrees and branches. A Python mesh retains that initial set of corners during optimization. Internal cuts use fixed fractions, so the lengths vary with live dimensions. `subdivisions` splits each report interval before this local refinement. It performs no search. [Mesh selection](meshing.md) is a separate operation. The [crossed dipoles](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md#changing-the-numerical-cuts) show why both methods can reject a split that would introduce a new electrical contact.

### Ports and power

Use a source current that accounts for the work done by the applied field. For a uniform voltage over a length L, a piece of length ℓ receives the fraction ℓ/L of the voltage. Apply those same fractions to the currents when recovering the port current. NEC-2 samples each driven piece at its center. The integrated calculation uses the mean over each piece. An arithmetic mean across unequal lengths would change the measurement.

Report `Z = V / I` and signed average power `½ Re(V I*)` with peak phasors. Sum over driven ports. For a circuit, distinguish wire current from total source current including the network. Use the same accepted power for gain normalization. Keep a separate integral of far-field power available for conservation checks. Subtracting losses from accepted power cannot test energy balance independently.

A [series load](series-loads.md#one-load-per-selected-interval) uses the same voltage and current weights. The impedance acts once across its original span. A resistance R dissipates ½ R |I|². Subdivision changes how that current is evaluated. It cannot multiply the number of physical resistors.

### Shared measurements and mesh checks

Use [`antsolve.diagnostics`](diagnostics.md) to check live wire, surface and axial solutions, or to integrate stored fields from a complete `RP 0` deck pattern. It can also compare signed currents, check reciprocity and test multiport passivity.

Both solvers bind their fields and normalization constants to the same [design solution](../antsolve/design/solver.py). The [wire-specific diagnostics](../antsolve/design/diagnostics.py) ask that solution for physical measurements, without accessing a basis or LU factors.

* `power_balance(station)` integrates the far field at two quadrature orders. Its residual is integrated radiation plus load loss minus accepted power. Integrate over the whole sphere in free space and over the upper hemisphere for a perfectly conducting plane. With finite soil this calculation refuses a balance because the power entering the ground is unknown.
* [`air_power(station)`](design.md#check-the-numerical-result-separately) checks a one-sided bound over `Soil` for either method. Compare upward radiation with accepted power less component loss. An excess can expose an impossible result even when the mesh appears stable.
* `box_flux(station, center_m=(0, 0, 15), half_size_m=0.5)` measures the real power leaving a one-metre cube around the two bends above. With the same example, `center_m=(0, 0, 1)` encloses the source. Antsolve gives residuals of −0.685 and −0.032 µW, respectively, for 179.19 µW of input. Compare `quadrature_change_w` with `residual_w` before interpreting the result. Use one scalar frequency in free space, no loads, and faces perpendicular to the wire crossings. The whole drive must be inside or outside. Run this check again with other box sizes.
* `surface_ring` samples local fields on a passive wire at a fixed distance from its first endpoint. The ring measures local field components and real normal flux density in W/m².
* `mesh_change` compares two solutions from the same method, physical layout, loads, excitation, frequencies and ground. It reports signed changes including impedance, gain and load loss. To compare methods directly, inspect their measurements separately.

The [tuning test](../tests/test_solver_optimization.py) adjusts a dipole's length at 299.792458 MHz with the feed width fixed. Both methods reached |X| below 10⁻⁷ Ω in three Newton steps using PyTorch derivatives on 21 segments. Each geometry was then solved unchanged with 42 segments.

| Method | Tuned length, m | Reactance on 42 segments, Ω |
| --- | ---: | ---: |
| NEC-2 | 0.4744365 | +1.1571 |
| Antsolve | 0.4738122 | +0.0084 |

Convergence of the optimizer says how well it solved the problem on the chosen mesh. Keep mesh selection and the final check outside the geometry update.

The [Yagi optimization](../examples/optimize_yagi.py) is also available in the source distribution. The [loaded dipole study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/study.py) passes `solve=method.solve` and the physical loads to [mesh selection](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/meshing/README.md). It binds that same method to the length search. Each new geometry gets a fresh resistor between its own drive endpoints. A 47-interval mesh then tests both selected lengths with both methods. The [results](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/solver-architecture-review.md#optimizing-geometry) include a missed NEC-2 stability target.

## What is shared

The [original capability audit](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md) compares the actual deck products against the installed interpreter's [supported input scope](backend.md#current-scope). Its checks include ordinary wire models, mixed structures, circuits, incident waves, plot files and restarts.

| Boundary | Shared meaning | Formulation-specific work |
| --- | --- | --- |
| Wire, patch and mixed geometry | Resolved nodes, dimensions, oriented surfaces, contacts, original segment and patch addresses | Choose basis functions and mesh, enforce junction conditions, recover current samples in A or surface densities in A/m. A sharp input bend stays sharp unless the user changes the geometry. |
| Material, load and ground | Electrical environment and original attachment locations. Distinguish a lumped element from impedance per metre. | Apply the load once or integrate its distributed value. Compute ground interactions, losses and field projections with the selected method. |
| Sources and external circuits | Peak phasors, polarity, drive support, incident wave, physical network terminals and requested observations | Apply the excitation and recover the corresponding terminal currents. Reuse those same operations to obtain the terminal admittance matrix. Circuit equations operate on that matrix. An explicit pair of conductors still radiates as part of the structure. |
| Near fields and patterns | Coordinates, grid order, complex components, units and normalization | Evaluate the fields of the actual solution. Expose any method-specific constants used for wavelength, power and angle conversion. |
| History and files | Input dialect, ordered triggers, restarts, print selections, file lifetimes and output layout | Factorization and saved numerical state belong to their producing solver. A native NEC-2 save is usable only by a method that understands its factors and conventions. |

**Reuse stays local to a run.** The interpreter controls when an execution needs new factors, new currents or only another observation. The solver can rebuild when reuse would be invalid. Carry changes in geometry, mesh, medium, frequency, loading and numerical options into the preparation's lifetime. A new job can inherit an explicitly saved file. An unrelated run cannot inherit the factors. A save must work without a fictitious source.

**Numerical controls.** Omitting `KH` selects a one-wavelength cutoff for NEC-2 and full integration for Antsolve. An explicit `KH` applies the specified far approximation. Antsolve interprets `EK` as a higher-order transverse correction in the local potential. Compatibility mode uses the historical extended kernel. Input dialect, solver choice and report layout are independent.

## Package boundary and evidence

The installed [scheduler](../antsolve/backend.py) controls preparation, excitation and observation reuse. The [historical adapter](../antsolve/system.py) and [shared wire adapter](../antsolve/solvers/deck.py) supply the method-specific operations. Both produce `antsolve.Run` and its normal result records. The [writer](../antsolve/writer.py) labels Antsolve and refined calculations. Unmodified NEC-2 calls keep their historical headings. The [interpreter](../antsolve/program.py), [file adapter](../antsolve/files.py) and low-level NEC-2 `wire_plan` remain in place.

On the [113-case replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/README.md#replay-on-existing-inputs) the shared collocation adapter reproduces all untimed NEC-2 listings and output files with the historical executor bypassed. Antsolve completes all 113 programs. Each of its 274 scheduled actions agrees with a fresh solve of the same method. The [87-case capability audit](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md) overlaps with this replay and checks a wider range of output products. [Historical regression](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/check.md) and [independent qualification](qualification.md) answer different questions.

Both methods implement the tested categories. [Native saved systems](ngf.md) require unrefined NEC-2. [Checkpoints](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/checkpoints.md) encode method-specific factors. Read the [accuracy guide](galerkin.md) for situations where refinement alone can be misleading.

The [architecture review](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/solver-architecture-review.md) records the module boundaries at the time of the review. See the [current costs](galerkin.md#what-it-costs). The [physics log](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/log.md) tracks how to assess improvements. Compare cost at comparable accuracy, convergence under independent mesh changes, local conservation and derivatives.
