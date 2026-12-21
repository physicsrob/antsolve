# Insulation and a physical feed gap

Strip 2 mm of insulation from each side of a dipole feed. How much
of the electrical change came from the missing insulation? To find
out, we need the fields where the plastic ends, the metal begins and
the current crosses the air gap.

`Modern().solve_dipole` resolves that cross section for **one straight,
symmetric dipole in free space**. The conductor is a perfect circular
cylinder. The jacket is a homogeneous, nonmagnetic dielectric and can
touch the metal. All of this calculation runs in NumPy and PyTorch on
the CPU.

![An axial cut through solid rods with current across an air gap, and a continuous hollow tube with a driven span](figures/dipole-section.svg)

## Specify the metal, feed and insulation

The metal runs along z from −250 to +250 mm, with 2 mm missing from
the middle. On the positive arm the metal starts at 1 mm. The jacket
starts at 3 mm and ends at 245 mm. Both the geometry and the source
are symmetric about the midpoint.

```python
import torch
from necneo import Modern
from necneo.solvers.axial import AirGap, Jacket

solver = Modern()
rod = dict(length=0.500, radius=0.001, frequency_hz=285e6,
           feed=AirGap(width=0.002, source_radius=0.0005))
er = torch.tensor(2.3, dtype=torch.float64, requires_grad=True)
jacket = Jacket(outer_radius=0.0015, epsilon_r=er - 0.05j,
                start=0.003, end=0.245)

bare = solver.solve_dipole(**rod)
coated = solver.solve_dipole(**rod, jacket=jacket)
print("Change in ohms", (coated.impedance - bare.impedance).item())
print("Heat per accepted watt", (coated.absorbed_power() / coated.accepted_power).item())
print("Reactance slope", torch.autograd.grad(coated.impedance.imag, er)[0].item())
```

Use metres throughout, including both radii. `length` is tip to tip
including the feed. `outer_radius` includes the metal. A loss of
`0.05` enters as `-0.05j` under the positive-time convention. The example
changes the real permittivity while holding this loss fixed.

At 285 MHz, the [refined calculation](../experiments/field/insulated/README.md)
gives **72.47 + j2.19 Ω bare** and **75.88 + j23.76 Ω insulated**.
The jacket absorbs **5.13 mW per accepted watt**. A separate surface
integral calculation agreed within 0.001% on the impedance change,
heating, radiation, broadside field and material sensitivity.

Where you strip the wire matters. On a [second dipole](coated-dipole.md),
exposing the last 4 mm at each tip raised the predicted resonance by
9.37 MHz. Removing 2 mm around the feed moved it by only −0.15 MHz.

Omit `start` and `end` to cover the entire length of each arm and
leave a physical feed gap open. Both coordinates are distances from
the midpoint. They specify the dielectric for `start <= abs(z) <= end`.
An `inner_radius` larger than the metal radius leaves a layer of air.
For example, a short detached collar centred on the feed can use
`Jacket(0.0015, 2 - 0.1j, start=0, end=0.002, inner_radius=0.00105)`.

## What crosses the gap?

With `AirGap`, flat metal disks face one another. An ideal current
flows in the positive z direction across the gap, uniformly within
the specified source radius. The voltage follows from the work of the
**total** electric field on this current, including its own field.
The solver scales that solution to `voltage`, which defaults to 1 V peak.

That detail matters even for a tiny gap. In a [separate calculation](../experiments/assembly/feed/README.md)
on bare rods, increasing the current radius from 0.25 to 0.75 mm
moved the reactance from 2.69 to 1.90 Ω. The air gap stayed at 2 mm.
A real connector, coaxial shield or balun needs its own geometry.

For a continuous, hollow, open-ended tube use a voltage spread over
unbroken metal. A 2 mm span with the same external dimensions is

```python
from necneo.solvers.axial import VoltageSpan

tube = dict(rod, feed=VoltageSpan(width=0.002))
open_tube = solver.solve_dipole(**tube)
```

The mean current through that span sets the power drawn from the
source. A jacket with no explicit `start` covers the span too.
This is also the drive convention for the [surface examples](assemblies.md).

## Check a result

Run [the example](../examples/insulated_dipole.py) with `--level 1`,
then `--level 2` and, for a closer check, `--level 3`. Each level refines
the edges of the rods and dielectric as well as the surrounding air.
Compare the change you care about on successive meshes. If the jacket
has little effect, comparing just the two *total* impedances can conceal
a large error in the difference.

For a very small load, keep the same geometry and replace just its
permittivity with 1 for a second baseline. On a [short collar](../experiments/field/flux/README.md),
this reduced the error in a small field change from 2.91% to 0.0047%
on the first mesh. The uncoated antenna should also agree with
this transparent control as you refine.

* `current` is peak amperes. `impedance` is the complex voltage divided
  by current. `relative_residual` checks the numerical equation.
* `far_field([[1, 0, 0]])[0]` gives the three Cartesian components
  of $r e^{jkr} E$ at broadside in volts, referred to the midpoint.
  `radiated_power(order=16)` integrates the whole pattern.
* `accepted_power` should agree with `radiated_power() + absorbed_power()`.
  Radiation comes from the field in air. Heat comes from the electric
  field throughout the jacket. Each is in watts.
* Use a fixed level, geometry, frequency and observation directions
  when differentiating. Relative permittivity and peak voltage accept
  PyTorch tensors. Geometry and frequency sweeps require a fresh solve.

The solver stops if the mesh is too coarse for the material, the
algebraic residual is too large or the jacket draws more real power
than the source supplies beyond the numerical allowance. A [local
voltage check](../experiments/field/gap/README.md) can also catch an
unresolved source smaller than the rod. A successful solve still needs
a refinement comparison for the quantity you want.

The [numerical checks](../experiments/field/README.md) include dielectric
ends, source work, complex fields and material sensitivities. A
[comparison with a measured coated dipole](coated-dipole.md)
shows why a check at resonance alone can miss a large discrepancy
in the rest of the admittance curve.

Rotational symmetry is essential here. For a [bent insulated feeder](insulated-doublet.md)
use `Modern.solve_surfaces` with its thin-jacket approximation. It
also supports [detached objects](assemblies.md) with an air gap to
the wire. Neither method adds insulation to NEC cards. Use the
[uniform line calculation](line-parameters.md) for two parallel
insulated wires when you need differential line parameters.
