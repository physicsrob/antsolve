# Python API review for antennas in their surroundings

**Can I describe the installation from a drawing and find the impedance at the tuner?**
On the [insulated doublet](insulated-doublet.md), the same copper wire
forms the two arms and both sides of the feeder. The line passes a wall
above soil. Moving the wall can change both the load and the current balance.

## What the designer had to supply

The [original example](../examples/insulated_doublet.py) needed two more
scripts. The antenna builder in [feeder_clearance.py](../examples/feeder_clearance.py)
interleaves the physical dimensions with a particular study's local
refinement near each bend. Its caller needs to know that straight sections
18 and 8 locate the two feeder wires. Those numbers can change when
someone divides one span into two to control the mesh.

The model itself already has the right pieces. A single conducting path
preserves current through the turns. A jacket follows the metal. The
wall has its own position and material. The ground stays in place when we
remove the wall to measure its effect. No constraint forces equal and
opposite currents on the two wires.

## What changed

The [new example](../examples/ladder_fed_doublet.py) runs with the installed
package, PyTorch and a C++17 compiler. A
[geometry builder](../antsolve/solvers/joint/doublet.py)
converts the specified axes and bend radii into the existing circular
arcs and straight spans. It returns a surface `Port`, just as
[`bonded_rod`](bond.md) does. Its `legs()` method identifies the two
straight runs for the [current measurements](feeder-site.md#read-the-currents-on-both-wires).

* **Dimensions.** Each feeder wire has its own position. With the default
  drive, widening the line also widens the source. Set `drive_span` to
  isolate spacing changes. The solver receives the rounded geometry,
  including any undriven leads.
* **Resolution.** Counts and grading change the numerical cuts. Arm tips,
  bend radii and voltage span stay fixed. A caller can use
  [`TubePath`](assemblies.md#describe-a-bend) for a different route or
  to control individual cuts.
* **Calculation.** The builder performs no solve. Drive, material,
  translation, preparation and result types are unchanged. The
  [tests](../tests/joint/test_doublet.py) check an independently drawn
  route, sloping line, unequal arms, a fixed drive on two spacings,
  partial insulation and a wall derivative above soil.

## Which interface should own a change?

| Design task | Entry point | What can vary during differentiation |
| --- | --- | --- |
| Trim arm lengths or move a guide on bare wire | [`antsolve.design.solve`](design.md) | Wire positions and radii on fixed cuts |
| Move a panel beside an insulated feeder | [`DefaultSolver.prepare_surfaces`](ladder-fed-doublet.md) | Body translations, jacket outer radius, permittivities and voltages |
| Resolve an air gap or coaxial pin on a symmetric antenna | [`solve_dipole`](insulation.md) or [`solve_monopole`](coaxial-feed.md) | Drive and jacket permittivity on fixed geometry |
| Reproduce a historical deck and listing | [`antsolve.compat.simulate`](solver-interface.md) | Use the wire interface for a live design |

Automatically switching between these routes would also change the
source model, the available derivatives or the observations. Keep the
choice explicit. In particular, changing feeder spacing in the surface
model requires rebuilding the geometry.

Two usability risks remain. First, with multiple bodies, translations
and materials follow [different ordering rules](assemblies.md#keep-the-physical-and-numerical-choices-separate).
Keep the input sequences together and test each body in isolation.
Second, wire solutions expose `impedance_ohm` and surface solutions
expose `impedance`. Both use ohms, but the wire result can be a sweep
and the surface impedance requires a single driven port. Preserve these
public contracts when sharing [numerical checks](diagnostics.md).

## A dependency exposed by the review

The package [dependency check](../tests/test_architecture.py) failed on
the starting revision `af2418a`. The [surface solver](../antsolve/solvers/joint/solve.py)
imported the [grounded box calculation](../antsolve/solvers/joint/_image.py)
inside its constructor. That module imported the solver again to define
its result class. Lazy loading let a normal solve proceed with the cycle
still present.

`ImageSolution` now lives beside its parent `SurfaceSolution`. The image
module owns the reflected drive and plane boundary conditions. It no
longer imports the solver. The dependency check and the
[grounded box tests](../tests/joint/test_bond.py) pass, including power,
reciprocity and fields on the physical side of the plane.
