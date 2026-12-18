# Series loads on fixed physical intervals

The existing [loaded dipole](../../benchmarks/models/loaded.nec) puts a 12 Ω resistor and a 5 nH inductor in series with the source at segment 11. At 299.792458 MHz the expected change in input impedance is 12 + j9.418258 Ω. This identity tests placement, sign, total impedance and port current independently of the wire equation.

```python
from pathlib import Path
from experiments.solvers import NEC2, Galerkin

dipole = Path("benchmarks/models/loaded.nec").read_text()
bare = "\n".join(line for line in dipole.splitlines() if not line.startswith("LD ")) + "\n"
for solver in (NEC2(), Galerkin()):
    for cuts in (1, 2):
        a, b = [solver.simulate(d, subdivisions=cuts).results[0] for d in (bare, dipole)]
        print(solver.name, cuts, b.impedances[0] - a.impedances[0], b.solution.loss)
```

## Attach a component to physical points

Build a horizontal dipole 0.3 m above a perfect conductor. Give the source and the series component the same two terminal points. The field integral and the circuit use the same accepted power.

```python
from experiments.solvers import NEC2, Galerkin, PerfectGround, SeriesLoad
from necneo.design import Point, Voltage, mesh_for, wire
from necneo.design.diagnostics import power_balance

a, b = Point(-0.01, 0, 0.3), Point(0.01, 0, 0.3)
wires = {
    "left": wire(Point(-0.25, 0, 0.3), a, radius=0.001),
    "right": wire(b, Point(0.25, 0, 0.3), radius=0.001),
}
feed = Voltage(a, b)
coil = SeriesLoad(a, b, resistance_ohm=12, inductance_h=5e-9)
mesh = mesh_for(wires, feed, counts={"left": (10,), "right": (10,)})
for solver in (NEC2(), Galerkin()):
    station = solver.solve(
        wires, feed, loads=[coil], ground=PerfectGround(),
        frequency_hz=299_792_458, mesh=mesh,
    )
    balance = power_balance(station)
    print(station.solver, station.impedance_ohm.item(),
          station.load_loss_w.item(), balance.residual_w.item())
```

Each load spans one leg between adjacent points of a wire or the voltage span. Reuse the actual `Point` objects. For a component partway along an arm, put both terminal points on its wire route. Reversing the component or reordering the declarations preserves the circuit. A second component on the same span adds in series. Values are fixed, nonnegative numbers in Ω, H and F. Zero omits the corresponding element. Geometry and frequency remain differentiable.

These [physical attachment checks](../../tests/test_solver_components.py) also use a feed load and an off-center load on the public 41-segment horizontal dipole. They compare the design and deck entry points on both sets of cuts, in free space, over perfect ground and over soil. The [three-port check](../../tests/test_solver_termination.py) applies voltages to individual pieces of a bare T junction. Terminating its measured admittance matrix separately recovers the loaded currents, loss and charge, even when a terminal falls inside a reporting interval.

## One load per selected interval

The [deck adapter](deck.py) uses the active load group from the interpreter. `LD 0` assigns one series impedance to each selected original segment. A nonzero tag counts occurrences across wires sharing that tag. Zero selects absolute segment numbers. Under symmetry the historical calculation copies the first cell after checking the entered cards for overlapping loads. The experimental path preserves both behaviors. Other loading laws still require separate treatment.

The [load calculation](loading.py) uses the same interval endpoints and length fractions as the source calculation. Splitting the interval into pieces gives a column of weights *w* whose entries add to one. If *i* contains the current of each piece, the load sees a single current *I* = *w*ᵀ*i*. A series impedance *Z* returns the voltage drop *wZI* to the equation and dissipates ½ Re(*Z*) |*I*|² in watts. Follow the selected solver's convention for the piece currents. NEC-2 uses center samples and Galerkin uses integral means. The original current table retains the requested center samples.

The matrix contains the load before factorization. Changes of excitation can reuse that factorization. Voltage and current use the same weights, so the work computed from the individual voltage drops sums to the work at the load. Giving each piece its own current and its own share of *Z* would change the circuit.

## What the checks establish

The [circuit tests](../../tests/test_solver_loads.py) include an off-center source, a capacitor sweep and a remote load. In the remote case two sets of complex voltages on an unloaded antenna recover the two-port admittance matrix. Solving the external termination independently predicts source and load currents, loss, all wire currents and the complex fields. The tests also deliberately copy and split a load across three pieces to check that both mistakes are detectable.

The [attachment and derivative tests](../../tests/test_solver_loading.py) check repeated tags, ranges, overlapping cards, symmetry, replacement, cancellation and drive reuse. A load spanning three equal thirds with one, three and two internal pieces exercises unequal weights. Forward and reverse PyTorch derivatives of input resistance, reactance and loss are checked against finite differences in frequency, length and radius on fixed cuts.

A separate power check integrates the complex far field of the vertical dipole. It uses axial symmetry and Gauss–Legendre quadrature in cos(θ). Orders 12 and 24 agree at the precision shown. Each entry gives (integrated radiation + load dissipation) divided by accepted power.

| Internal cuts | NEC-2 collocation | Galerkin |
| --- | ---: | ---: |
| Original 21 | 0.9993004 | 1.0000071 |
| Two pieces per interval, 42 total | 0.9998337 | 1.0000071 |
| Two pieces in intervals 1 and 11, three in 7, 25 total | 1.0497055 | 1.0000071 |

The circuit tests pass on every mesh above. The uneven cuts produce nearly 5% excess power in the collocation result. This demonstrates why the antenna still needs an independent energy check. A small total residual also leaves [local errors](../galerkin/flux.md) open.

Run `python -m unittest tests.test_solver_loads tests.test_solver_loading` from the checkout.
