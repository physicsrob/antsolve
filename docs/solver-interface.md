# Choosing a solver

For a new calculation use the default. To reproduce a historical listing
select NEC-2 and keep the original segment boundaries. The same choice
works for a [deck](backend.md) or a [Python wire design](design.md).

| Calculation | Python | Command line | Result ID |
| --- | --- | --- | --- |
| Default solver | `DefaultSolver()` | Omit the flag or use `--solver default` | `"default"` |
| NEC-2 compatibility solver | `NEC2()` | `--compat` or `--solver nec2` | `"nec2"` |

Earlier scripts using `Galerkin()` or `--solver galerkin` still select the default solver.

`antsolve.simulate`, `antsolve.execute`, `antsolve.read_green` and
`antsolve.design.solve` use `DefaultSolver()`. Import the corresponding
functions from `antsolve.compat` for NEC-2. A run, each action and a
design result record `solver` and `subdivisions`.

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

For either solver, use [`Soil`](design.md#which-ground-calculation) with
`ground_model="sommerfeld"` for a half-space at fixed frequencies.
The faster `"reflection"` approximation permits frequency derivatives.
A deck specifies ground through `GN`. Both solvers accept
[series loads](series-loads.md) and different radii for the two arms.
Specify the drive's own radius when its endpoints have different
radii or independent derivatives.

## What is shared

Keep the conductor dimensions, connections, load positions, drive span
and requested measurements the same when comparing methods. The
[deck interpreter](backend.md#program-and-results) also preserves card
order, trigger behavior, output files and report layout. A solver can
refine the wire internally and still return each current at the
original segment center.

`subdivisions` splits each report interval without moving the terminals
or multiplying a lumped load. On a driven interval, a piece of length ℓ
receives ℓ/L of the total voltage across length L. Combine currents with
those same weights to find the work of the source. NEC-2 samples each
piece at its center. Antsolve uses the mean current along it. This is
why a port current can differ from a current in the printed table.

A uniform split can put a new junction at a crossing. Both methods
[reject a split](validation.md#does-it-reproduce-nec-2) that changes
connectivity. Use [mesh selection](meshing.md) separately, then hold
the cuts fixed during each geometry step. To select a mesh for NEC-2,
pass `solve=antsolve.compat.solve` to `antsolve.design.optimize_mesh`.

## How the default solver integrates the field

The [sliding-wire experiment](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/integration/README.md) showed why the integral matters. A narrow field peak moved between sampling points and reversed an optimization gradient. Analytical boundary terms resolved that problem for the original line model. Antsolve uses those integrals inside a [finite-radius wire calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-equations).

For each pair of wire intervals, use analytical endpoint formulas for parallel wires where they are well conditioned. For close skew pairs retain the boundary and corner terms and resolve the remaining integrals near closest approach. Well separated pairs use low-order tensor quadrature. Add a reciprocal local approximation to the potential on the wire surfaces. Galerkin testing integrates the equation against each current basis function. With `KH` omitted, the default has no distance cutoff.

Antsolve adds internal cuts at open ends, turns of at least 45° and
branches. The Python mesh preserves those choices while dimensions
change. An explicit `KH` selects a far approximation in both methods.
Omitting it gives a one-wavelength cutoff in NEC-2. `EK` selects the
historical extended kernel in NEC-2 and a higher-order transverse
correction to the local potential in Antsolve.

Doubling the internal unknown count roughly quadruples dense matrix
storage and multiplies factorization work by eight. Antsolve can
[assemble large wire grids in blocks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#large-wire-grids)
in free space or over a perfect conductor. See [measured costs](validation.md#what-it-costs).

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

## Shared measurements and mesh checks

1. Compare two solutions on different cuts using `mesh_change`, holding
   the method, physical antenna, drive, loads, frequencies and ground fixed.
2. In free space or over a perfect plane, use `power_balance` to compare
   integrated radiation plus load losses with accepted power. Over
   [finite soil](design.md#check-the-numerical-result-separately),
   `air_power` checks that upward radiation fits within the available power.
3. For a local check on an unloaded wire at one frequency in free space,
   use `box_flux(station, center_m=(0, 0, 15), half_size_m=0.5)`.
   It encloses the doublet bends above. Centering at `(0, 0, 1)` encloses
   the entire drive. The default solver gives residuals of −0.685 and
   −0.032 µW, respectively, for 179.19 µW of input. Compare
   `quadrature_change_w` to `residual_w` and vary the box size. Cross
   wires perpendicularly and keep the whole source inside or outside.
   `surface_ring` samples fields and normal flux near one passive wire.

The [worked checks](diagnostics.md) include a stored deck pattern,
reciprocity and passivity. See also the [wire measurements](design.md)
and the [comparison against independent methods](validation.md#beyond-nec-2).

## Saved calculations

Read a [saved system](ngf.md) with the same solver, dialect and
subdivisions. `antsolve.compat.read_green` or `--compat` reads native
NEC-2 saves and refined NEC-2 version 1 checkpoints. The default solver
writes [version 5](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/checkpoints.md#which-file-belongs-to-which-solver) for `GN 2` wires
without an explicit `KH` and version 4 otherwise. Regenerate older
factors with `WG`, including versions 1–3 of the Galerkin preview and
version 4 for the affected ground case.

## When a wire model is insufficient

These additional Python calculations are available on `DefaultSolver`.

| Physical model | Method |
| --- | --- |
| [Tubes, metal sheets and dielectric bodies](assemblies.md), including a [jacketed feeder](insulated-doublet.md) | `prepare_surfaces` or `solve_surfaces`. First use requires a C++17 compiler. |
| [Straight dipole with insulation and a physical gap](insulation.md) | `solve_dipole` uses rotational symmetry. |
| [Coaxial monopole on a disk or plane](coaxial-feed.md) | `solve_monopole` uses the same symmetry. |
| [Uniform two-wire cross section](line-parameters.md) | `line_parameters` gives differential line properties. |

The last three need no compiler. For limitations of each physical model
see the [measurement guide](accuracy.md).
