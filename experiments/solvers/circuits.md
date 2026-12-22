# Two-ports, transmission lines and coupling

The circuit measurements below use the earlier line model. Antsolve uses the same port and network equations on its own current basis. See the [current circuit tests](../../tests/test_solver_circuits.py).

Both solvers can run voltage-driven decks with `NT` or `TL` networks. They also support a separate sequence of `CP` coupling measurements. The [straight line between two parallel dipoles](../../benchmarks/networks/free/direct.nec) is a small example.

```python
from pathlib import Path
from antsolve import NEC2, Galerkin

data = Path("benchmarks/networks/free/direct.nec").read_bytes()
for solver in (NEC2(), Galerkin()):
    result, = solver.simulate(data, subdivisions=2).results
    print(solver.name, result.impedances[0], result.solution.network_loss)
    for terminal in result.solution.terminals:
        print(terminal.segment, terminal.voltage, terminal.current)
```

`TL` describes an ideal circuit. To model radiation or common-mode currents on a physical feed line, include its conductors in the geometry. These circuit cards apply to decks. The Python design interface is unchanged.

## What a terminal measures

The [adapter](../../antsolve/solvers/circuits.py) locates each connection on the original segment. The voltage on piece *k* is its fraction of the interval length times the total terminal voltage. The corresponding terminal current is the sum of the piece currents with those same weights. This preserves complex work across subdivisions. NEC-2 uses each piece's center current, and Galerkin uses the integral mean. Wire reports continue to sample the original centers. The [series load](loading.md) on an interval uses the same terminal current.

Both methods solve the unit drives together using the existing structure factors. Each column of the resulting antenna admittance *Y* measures every terminal for one unit voltage. Any existing wire loads are already present. The external circuit has admittance *C*. For the prescribed voltages at the driven terminals, the remaining voltages solve the floating rows of (*Y* + *C*) *V* = 0. The solver combines the responses to obtain currents, charge, load loss and fields. Replacing or cancelling the circuit can reuse the structure factors.

The historical and shared wire adapters share [one circuit calculation](../../antsolve/networks.py). It orders the terminals, constructs *C*, solves for floating voltages and accounts for work. The Kirchhoff check uses the wire currents returned by the final combined drive plus *C V*. Recomputing *Y V* here would miss a disagreement between the unit probes and the actual response. The [circuit tests](../../tests/test_network_adapter.py) deliberately introduce such a disagreement.

Coupling measurements also need a consistent wire operator across the drives of a `CP` sequence. The [restart tests](../../tests/test_solver_circuits.py) compare effective `EK` and `KH` settings after inheritance from a checkpoint. Repeating the same setting is harmless. A change to the operator invalidates the sequence. Native NGF retains its original conventions.

* The source table includes circuit current. The connection table reports antenna current only. Floating terminals precede driven terminals in order of first appearance within each group.
* Network loss in watts is ½ Re(*V*ᴴ *C* *V*). The report accounts for wire loads separately. The normalized Kirchhoff residual measures the net current at floating terminals relative to the source currents.
* A nonpositive `TL` length uses the distance between the original segment centers. Negative characteristic impedance selects a crossed line. The [existing network calculations](../../antsolve/networks.py) retain shunts, the half-wave singularity guard and the conditioning check. Small-pivot diagnostics use the original interval lengths in wavelengths.
* The `EX` asymmetry diagnostic uses both directions of the measured antenna admittance before adding the circuit. A `CP` sequence measures the declared terminals in order on each matching single-source drive. The [coupling calculation](../../antsolve/coupling.py) averages the two mutual admittances for each pair. Additional observations of a previous solution contribute no new drive. The deck interpreter still requires a single frequency and no networks for `CP`.

## Checks and results

Run `python -m unittest tests.test_solver_circuits` from the checkout. The [tests](../../tests/test_solver_circuits.py) compare the shared NEC-2 path on the original intervals against the installed executor. All **38 untimed listings matched** across the two input dialects, covering six [network decks](../../benchmarks/networks), six [pivot controls](../../tests/test_network_pivots.py) and seven [coupling sequences](../../tests/test_coupling_reference.py) per dialect. The shared path runs with the installed executor and its network solver disabled during this comparison.

A separate test uses two unequal dipoles with two sources, three floating terminals, two lines, one admittance network and a series load. It drives each piece of a subdivided interval separately and solves the circuit independently in NumPy. This checks both solvers' source and terminal phasors, current and charge tables, near and far fields and power accounting. The table gives representative results at 299.8 MHz.

| Measurement | NEC-2 | Galerkin |
| --- | ---: | ---: |
| Largest source current difference from the independent calculation | 1.8 × 10⁻¹⁶ A | 7.8 × 10⁻¹⁸ A |
| Relative Kirchhoff residual | 4.3 × 10⁻¹⁶ | 2.8 × 10⁻¹⁶ |
| Maximum relative admittance asymmetry | 0.0737 | 4.4 × 10⁻¹⁴ |
| Change in the separate CP input impedance if wire-center samples replace terminal currents | 0.244 Ω | 0.302 Ω |

Small circuit residuals establish current balance at the terminals. The observed asymmetry on the uneven NEC-2 mesh illustrates why the antenna still needs independent reciprocity and energy checks.
