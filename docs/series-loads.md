# Wire loading on fixed physical intervals

Add a 12 Ω resistor and a 5 nH inductor in series with the source
on segment 11 of the [half-wave dipole](../examples/half.nec).
At 299.792458 MHz the input impedance should increase by
**12 + j9.418258 Ω**. That change tests placement, sign, total
impedance and port current independently of the wire equation.
Run this example from the directory containing `examples/`.

```python
from pathlib import Path
from antsolve import NEC2, DefaultSolver

bare = Path("examples/half.nec").read_text()
dipole = bare.replace("GE 0\n", "GE 0\nLD 0 1 11 11 12 5e-9 0\n")
for solver in (NEC2(), DefaultSolver()):
    for cuts in (1, 2):
        a, b = [solver.simulate(d, subdivisions=cuts).results[0] for d in (bare, dipole)]
        print(solver.name, cuts, b.impedances[0] - a.impedances[0], b.solution.loss)
```

## Attach a component to physical points

Build a horizontal dipole 0.3 m above a perfect conductor. Give the source and the series component the same two terminal points. The field integral and the circuit use the same accepted power.

```python
from antsolve import NEC2, DefaultSolver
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
for solver in (NEC2(), DefaultSolver()):
    station = solver.solve(
        wires, feed, loads=[coil], ground=PerfectGround(),
        frequency_hz=299_792_458, mesh=mesh,
    )
    balance = power_balance(station)
    print(station.solver, station.impedance_ohm.item(),
          station.load_loss_w.item(), balance.residual_w.item())
```

Each load spans one leg between adjacent points of a wire or the
voltage span. Reuse the actual `Point` objects. For a component
partway along an arm, put both terminal points on its wire route.

Reversing the component or reordering the declarations preserves
the circuit. A second component on the same span adds in series.
Values are fixed, nonnegative numbers in Ω, H and F. Zero omits
the corresponding element. Geometry and frequency remain
differentiable.

To compare two meshes, keep the component terminals fixed and
subdivide the leg between them. Moving a terminal to the nearest
new segment center changes the physical circuit.

## One load per selected interval

Both solvers accept six wire loading laws in either deck dialect.
The [deck adapter](../antsolve/solvers/deck.py) uses the active load
group, including replacement and cancellation by `LD -1`. A nonzero
tag counts matching segments across all wires with that tag. A zero
tag selects absolute segment numbers. Under symmetry both solvers
check the entered cards for overlapping loads before copying the
first cell.

On a [restart](ngf.md), a new load can act only on added wires.
A nonzero tag counts matching segments among the added wires.
A zero tag with no segment range selects all added wires. An explicit
absolute range still uses the combined numbering. To change a saved
wire's load, rebuild the original system and save it again.

| Card | Model on one original segment | Treatment under internal subdivision |
| --- | --- | --- |
| LD 0 | Series RLC | One component |
| LD 1 | Parallel RLC | One component |
| LD 4 | Fixed complex impedance R + jX | One component |
| LD 2 | Series RLC per metre | Distributed along the interval |
| LD 3 | Parallel RLC per metre | Distributed along the interval |
| LD 5 | Wire conductivity in S/m | Distributed internal impedance |

### Lumped components

The [load calculation](../antsolve/solvers/loading.py) uses the same interval endpoints and length fractions as the source calculation. Splitting the interval into pieces gives a column of weights *w* whose entries add to one. If *i* contains the current of each piece, the load sees a single current *I* = *w*ᵀ*i*. A series impedance *Z* returns the voltage drop *wZI* to the equation and dissipates ½ Re(*Z*) |*I*|² in watts. Follow the selected solver's convention for the piece currents. NEC-2 uses center samples and Galerkin uses integral means. The original current table retains the requested center samples.

The matrix contains the load before factorization. Changes of excitation can reuse that factorization. Voltage and current use the same weights, so the work computed from the individual voltage drops sums to the work at the load. Giving each piece its own current and its own share of *Z* would change the circuit.

### Distributed RLC and conductor loss

The [historical impedance functions](../antsolve/kernels/loads.py) evaluate each card on the selected **original** interval. Let *d* be its length in metres and *u* = j 1.883698955 × 10⁹ / λ, using the wavelength λ in metres. For a complete RLC circuit, the two cards use the following impedances.

- LD 2 gives *Z* = *d*(*R* + *uL*) + 1/(*udC*).
- LD 3 gives 1/*Z* = 1/(*dR*) + 1/(*udL*) + *udC*.

The capacitive contribution depends on the original interval length. Changing the segment count in the deck can change this circuit. Internal subdivision keeps the specified interval and distributes *Z/d* uniformly along it. LD 5 uses the historical ZINT calculation at the wire radius, conductivity and frequency. Its impedance per metre is independent of interval length.

A piece of length *s* gets impedance *Zs/d*. The local voltage drop follows the local current. Collocation uses the current at the piece center. Galerkin integrates the product of the test current and trial current along the piece, with conjugation of the test current. The same integral gives the load loss, ½ Re(*Z/d*) ∫ |*I*|² ds.

For the sinusoidal current *I(t)* = *a* + *b* sin(*kt*) + *c* cos(*kt*) centered on the piece, the mean, sine and mean-free cosine are orthogonal. With wavenumber *k*, *x* = *ks*/2 and sinc(*x*) = sin(*x*)/*x*, the mean squared magnitude is

|*mean I*|² + ½(1 − sinc(2*x*)) |*b*|² + (½(1 + sinc(2*x*)) − sinc²(*x*)) |*c*|².

The formulation includes both variance terms in the matrix and the loss. Squaring just the mean current would miss dissipation in a piece with a varying current.

## Check the power separately

Recovering 12 + j9.418258 Ω in the first example checks the circuit.
The antenna can still radiate too much power. In the second example
`balance.residual_w` is the integrated radiation plus coil loss minus
accepted power. [Check the angular integral and the wire mesh](diagnostics.md#power-and-mesh-sensitivity)
separately, especially with uneven cuts.
