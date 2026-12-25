# Insulation and a physical feed gap

How much does a jacket change a bare dipole’s input impedance?
Leave 2 mm of metal exposed at each feed terminal and 5 mm at each tip.
Compare the result with the same dipole stripped of all insulation.

`DefaultSolver().solve_dipole` resolves that cross section for **one straight,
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
from antsolve import DefaultSolver
from antsolve.solvers.axial import AirGap, Jacket

solver = DefaultSolver()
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
including the feed. `outer_radius` includes the metal. With the
positive-time convention the imaginary part of relative permittivity
is −0.05. The loss tangent is 0.05 / 2.3. The derivative holds the
imaginary part fixed.

At 285 MHz, the [level 3 calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/insulated/README.md)
gives **72.47 + j2.19 Ω bare** and **75.88 + j23.76 Ω insulated**.
The jacket absorbs **5.13 mW per accepted watt**. A separate surface
integral calculation agreed within 0.001% on the impedance change,
heating, radiation, broadside field and material sensitivity.

To isolate stripping at the feed, run the same jacket again with
`start=0.001`, where the metal begins. Keep `end=0.245`. Subtract this
impedance from the result with `start=0.003`. On the default mesh
(`level=1`), stripping those 2 mm on each side adds **0.108 Ω** of
reactance. Adding the remaining jacket to bare metal adds **21.57 Ω**.

Where you strip the wire matters. On a [second dipole](coated-dipole.md),
exposing the last 4 mm at each tip raised the predicted resonance by
9.37 MHz. Exposing the first 4 mm of each arm at the feed lowered it
by 0.34 MHz.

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

That detail matters even for a tiny gap. In a [separate calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/feed/README.md)
on bare rods, increasing the current radius from 0.25 to 0.75 mm
moved the reactance from 2.69 to 1.90 Ω. The air gap stayed at 2 mm.
A real connector, coaxial shield or balun needs its own geometry.

For a continuous, hollow, open-ended tube use a voltage spread over
unbroken metal. A 2 mm span with the same external dimensions is

```python
from antsolve.solvers.axial import VoltageSpan

tube = dict(rod, feed=VoltageSpan(width=0.002))
open_tube = solver.solve_dipole(**tube)
```

The mean current through that span sets the power drawn from the
source. A jacket with no explicit `start` covers the span too.
This is also the drive convention for the [surface examples](assemblies.md).

## Check a result

From the root of the source archive or checkout, run
[`python examples/insulated_dipole.py`](../examples/insulated_dipole.py)
with `--level 1`, then `--level 2` and `--level 3`. Each level refines
the edges of the rods and dielectric as well as the surrounding air.
Compare the change you care about on successive meshes. If the jacket
has little effect, comparing just the two *total* impedances can conceal
a large error in the difference.

For a very small load, keep the same geometry and replace just its
permittivity with 1 for a second baseline. On a [short collar](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/flux/README.md),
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
voltage check](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/gap/README.md) can also catch an
unresolved source smaller than the rod. A successful solve still needs
a refinement comparison for the quantity you want.

The [numerical checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/README.md) include dielectric
ends, source work, complex fields and material sensitivities. A
[comparison with a measured coated dipole](coated-dipole.md)
shows why a check at resonance alone can miss a large discrepancy
in the rest of the admittance curve.

Rotational symmetry is essential here. For a [bent insulated feeder](insulated-doublet.md)
use `DefaultSolver.solve_surfaces` with its thin-jacket approximation. It
also supports [detached objects](assemblies.md) with an air gap to
the wire. Neither method adds insulation to NEC cards. Use the
[uniform line calculation](line-parameters.md) for two parallel
insulated wires when you need differential line parameters.

## Insulation on a routed tube

A bent conductor can have bare tips, a bare section in the middle,
or both. A loose sleeve can leave air between the metal and the
plastic. Use the same `Jacket` with the [surface solver](assemblies.md).
This calculation treats the insulation as an electrically thin layer
and requires Linux or macOS with a C++17 compiler.

For an open path of length $L$, measure $s$ from its first rim along
the centreline. The plastic covers
$\mathrm{start} \leq |s-L/2| \leq \mathrm{end}$. The defaults are
zero and $L/2$. Even on an asymmetric path the reference point is
halfway along the metal. A drive away from this point has no effect
on where the cuts fall.

On a closed path measure $s$ from the first ring. For example,
`end=L/2 - 0.003` exposes 3 mm each way from that ring. Setting
`start=0.003` and omitting `end` puts the same bare length halfway
around the loop. In the latter case the jacket continues through
the first ring with no cut face there.

For a sleeve on just one arm or an off-center cut, give distances
from the **start of the path**. For example,
`Jacket(0.0015, 2.3, intervals=((0.012, 0.145), (0.170, 0.205)))`
covers 12–145 mm and 170–205 mm. Give one or more nonoverlapping pairs
in ascending order. The listed pieces share the same cross section
and material. Include a bare gap between consecutive pieces, or describe
them as one piece. To cross a loop's closing ring, list a piece starting
at zero and another ending at the total length. The solver joins them.
Use either `intervals` or the symmetric `start` and `end` convention.
Arclength intervals apply only to the surface solver.

Here the drive is on 10 mm of bare metal. Each tip has 4 mm exposed.
The sleeve starts 0.10 mm outside the metal and is 0.40 mm thick.

```python
from math import pi
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket, TubePath, align_jacket

path = TubePath((-0.09, 0, 0), (1, 0, 0))
path.line(0.09, 6, grading=2).arc(0.01, (0, 1, 0), 3)
path.line(0.01, 2, drive=True)
path.arc(0.01, (1, 0, 0), 3).line(0.09, 6, grading=-2)
half = 0.09 + pi * 0.01 / 2 + 0.005
cover = Jacket(0.0015, 2.3 - 0.01j, start=0.005, end=half - 0.004,
               inner_radius=0.0011)
port = align_jacket(path.port(0.001, m=1), cover)
system = DefaultSolver().prepare_surfaces(port, frequency_hz=300e6, order=8)
unwrapped = system.solve()
insulated = system.solve(jacket=cover)
print("Change in ohms", (insulated.impedance - unwrapped.impedance).item())
print("Jacket heat in watts", insulated.jacket_losses.item())
```

`align_jacket` inserts panel boundaries at the cut planes. It keeps
the metal shape, angular order and applied voltage gradient. Give it
a passive `RoundTube`, a `Port`, or all the ports sharing one tube
together. Call it again to add the cuts for another jacket, then
prepare once to compare all the choices on a common mesh. You can
also place the cuts yourself. Check convergence by refining both
sides of each cut and increasing the angular order on bends.

Each cut leaves an annular dielectric face. Current can still cross
the cut on the metal. The solver includes the reactions between
all the faces and the charge on the entire metal, including the
exposed sections. The [numerical checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/coverage/README.md)
compare with a calculation through the plastic on a straight wire.

For a partial or loose jacket, keep $k_0 b\sqrt{|\epsilon_r|}\leq0.05$
with $b$ the outside radius. Require $b/c\geq1.0001$ for jacket inner
radius $c$. Either set $c$ equal to the metal radius $a$ or leave
a resolved gap with $c/a\geq1.0001$. Hold the cuts and inner radius
fixed for derivatives. The outer radius and permittivity can vary.
The [clearance and field restrictions](insulated-doublet.md#when-to-trust-the-approximation)
use the full outside radius along the entire path, including exposed
metal. Avoid sampling fields close to the cuts or in the air layer.
