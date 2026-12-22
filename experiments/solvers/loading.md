# Wire loading on fixed physical intervals

The numerical tables below use the earlier line model. Antsolve keeps the load laws and source support and adds local wire intervals. See the [current loading tests](../../tests/test_solver_loading.py).

The existing [loaded dipole](../../benchmarks/models/loaded.nec) puts a 12 Ω resistor and a 5 nH inductor in series with the source at segment 11. At 299.792458 MHz the expected change in input impedance is 12 + j9.418258 Ω. This identity tests placement, sign, total impedance and port current independently of the wire equation.

```python
from pathlib import Path
from antsolve import NEC2, Galerkin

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
from antsolve import NEC2, Galerkin
from antsolve.design import PerfectGround, SeriesLoad
from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.design.diagnostics import power_balance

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

Both solvers accept the six historical wire loading laws in the free and fixed-column deck dialects. The [deck adapter](../../antsolve/solvers/deck.py) uses the interpreter’s active load group, including replacement and cancellation by `LD -1`. A nonzero tag counts occurrences across wires sharing that tag. Zero selects absolute segment numbers. Under symmetry the historical calculation copies the first cell after checking the entered cards for overlapping loads. Antsolve preserves both behaviors. The physical design entry point above continues to accept `SeriesLoad`.

| Card | Model on one original segment | Treatment under internal subdivision |
| --- | --- | --- |
| LD 0 | Series RLC | One component |
| LD 1 | Parallel RLC | One component |
| LD 4 | Fixed complex impedance R + jX | One component |
| LD 2 | Series RLC per metre | Distributed along the interval |
| LD 3 | Parallel RLC per metre | Distributed along the interval |
| LD 5 | Wire conductivity in S/m | Distributed internal impedance |

### Lumped components

The [load calculation](../../antsolve/solvers/loading.py) uses the same interval endpoints and length fractions as the source calculation. Splitting the interval into pieces gives a column of weights *w* whose entries add to one. If *i* contains the current of each piece, the load sees a single current *I* = *w*ᵀ*i*. A series impedance *Z* returns the voltage drop *wZI* to the equation and dissipates ½ Re(*Z*) |*I*|² in watts. Follow the selected solver's convention for the piece currents. NEC-2 uses center samples and Galerkin uses integral means. The original current table retains the requested center samples.

The matrix contains the load before factorization. Changes of excitation can reuse that factorization. Voltage and current use the same weights, so the work computed from the individual voltage drops sums to the work at the load. Giving each piece its own current and its own share of *Z* would change the circuit.

### Distributed RLC and conductor loss

The [historical impedance functions](../../antsolve/kernels/loads.py) evaluate each card on the selected **original** interval. Let *d* be its length in metres and *u* = j 1.883698955 × 10⁹ / λ, using the wavelength λ in metres. For a complete RLC circuit, the two cards use the following impedances.

- LD 2 gives *Z* = *d*(*R* + *uL*) + 1/(*udC*).
- LD 3 gives 1/*Z* = 1/(*dR*) + 1/(*udL*) + *udC*.

The capacitive contribution depends on the original interval length. Changing the segment count in the deck can change this circuit. Internal subdivision keeps the specified interval and distributes *Z/d* uniformly along it. LD 5 uses the historical ZINT calculation at the wire radius, conductivity and frequency. Its impedance per metre is independent of interval length.

A piece of length *s* gets impedance *Zs/d*. The local voltage drop follows the local current. Collocation uses the current at the piece center. Galerkin integrates the product of the test current and trial current along the piece, with conjugation of the test current. The same integral gives the load loss, ½ Re(*Z/d*) ∫ |*I*|² ds.

For the sinusoidal current *I(t)* = *a* + *b* sin(*kt*) + *c* cos(*kt*) centered on the piece, the mean, sine and mean-free cosine are orthogonal. With wavenumber *k*, *x* = *ks*/2 and sinc(*x*) = sin(*x*)/*x*, the mean squared magnitude is

|*mean I*|² + ½(1 − sinc(2*x*)) |*b*|² + (½(1 + sinc(2*x*)) − sinc²(*x*)) |*c*|².

The formulation includes both variance terms in the matrix and the loss. Squaring just the mean current would miss dissipation in a piece with a varying current.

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

The [load law tests](../../tests/test_solver_load_laws.py) check the same 36 minimal and padded listings used in the [pinned Fortran comparisons](../../docs/load-fields.md). They force the shared collocation path on the original cuts. Other checks cover the two dialects, frequency sweeps, symmetry with different cuts in each cell and fixed-mesh derivatives of input impedance and loss.

One test drives every internal piece of an unloaded 11-segment dipole individually. The measured admittance matrix and current waveforms predict the loaded response with an external circuit calculation. The circuit combines LD 1–4 and all three conductivity ranges, using [native ZINT values](../../tests/test_kernels.py). Independent 16-point Gauss–Legendre integration of the continuous currents checks Galerkin work. The collocation reference uses midpoint samples. Feed current and loss agree with these predictions to a relative tolerance of 10⁻⁸ on the original, doubled and uneven cuts. The same calculation predicts the wire current and charge tables.

Another test gives the 0.5 m dipole a radius of 1 mm, conductivity 10⁷ S/m and 1 V peak drive at 299.8 MHz. The loss columns show each solver’s reported value. The energy ratios use independently integrated wire loss and radiated power, each with 16-point quadrature, divided by accepted power.

| Internal pieces | Collocation loss (µW) | Galerkin loss (µW) | Collocation energy ratio | Galerkin energy ratio |
| --- | ---: | ---: | ---: | ---: |
| 21 | 25.2839 | 25.0355 | 0.9992064 | 1.0000081 |
| 42 | 24.9105 | 24.7892 | 0.9998114 | 1.0000081 |
| 25, uneven as above | 28.0595 | 24.9134 | 1.0571422 | 1.0000081 |

Run `python -m unittest tests.test_solver_loads tests.test_solver_loading tests.test_solver_load_laws` from the checkout.
