# How much of a wire needs to be a surface?

Start with a dipole in air. Bring a dielectric cube near one arm. Put a
metal reflector behind the cube. **How much does the reflector change
the detuning caused by the cube? How sensitive is that answer to a
millimetre of movement?** This problem exercises all three interactions without
adding a feed fixture, a weld or soil.

[Joint electromagnetic formulation](joint.md) ·
[First experiment and proposed accuracy targets](first-experiment.md) ·
[Existing evidence](../../docs/galerkin.md#where-to-check-a-result)

**[Read the results](../../experiments/physics/README.md)** or go straight
to the [three-object experiment](../../experiments/physics/joint/README.md).
The notes below preserve the original proposals and accuracy targets based
on source revision `ed8042a`. Each links to its follow-up calculations.
All the prototypes live outside the shipped solvers.

## What the studies suggest

The same metal can support several descriptions of its current. Begin
with a tube carrying current uniformly around its circumference. Allow
more current on the side facing a neighbor. Finally, let current flow
freely over the whole tube. Compare the three solutions on exactly the
same geometry. Apply each restriction consistently to excitation,
interactions and radiation.

That experiment can tell us where a cheap wire description works. It
can also expose the cost of using different descriptions of the current
in different parts of a calculation. Today's [cylinder correction](../../antsolve/solvers/integrals/cylinder.py)
affects the local interaction while the [radiation calculation](../../antsolve/solvers/kernels.py#L199)
uses a line. Whether that split is accurate enough near another object
is an open question.

A uniform solid admits a related simplification. The electric and
magnetic fields on its boundary determine its response throughout the
volume. A solid whose composition varies continuously inside is a strong
reason to solve for polarization throughout its interior.

## Three experiments to start in parallel

| Question | First calculation | What would change the plan |
| --- | --- | --- |
| Can we trust a conducting sheet? | [Illuminate a disk](conducting-surfaces.md) and compare its scattering and radius derivative with the analytical series. Then repeat the [thin-reflector experiment](../../experiments/solvers/default/README.md#open-reflector). | If the disk fails, resolve the sheet equation and edge integration before using it as a reference. |
| Can we trust a wire beside a solid? | [Predict the cube's initial effect](first-experiment.md) using the bare field. Independently [check a dielectric sphere](dielectric-boundaries.md) against its multipole solution. | A correct initial slope with a failing sphere points to finite-contrast physics or integration inside the dielectric calculation. |
| How many current modes does the wire need? | [Test two round conductors](close-conductors.md) against exact differential line impedance, its spacing derivative and [surface loss](conductor-loss.md). | If a compact basis misses the resolved solution, retain more angular modes where conductors interact strongly. |

Join the three experiments on the dipole, plate and cube. Compare the
change in impedance with and without the plate. Repeat at finite contrast
and with loss. Check absorbed power both from inward energy flux and from
the internal electric field. In the [straight cylinder study](../../experiments/galerkin/reference.md),
an under-resolved solution balanced power to fourteen decimal places
while getting the sign of the reactance wrong.

## Where the other studies fit

| Physical question | Decisive comparison |
| --- | --- |
| [Can a wire feed or join a metal surface?](wire-surface-junctions.md) | A shorted coaxial cavity tests a passive bond. The measured monopole on a box adds a feed. |
| [What does a real feed gap change?](feeds.md) | Compare two facing rod ends with an impressed field on continuous metal. A fixed shunt cancels in the change in admittance. |
| [What changes around a bend or branch?](bends.md) | Release surface currents locally and check magnetic flux through displaced patches of metal. |
| [Does a tubing step matter to a Yagi?](diameter-steps.md) | Resolve the annular shoulder in an axisymmetric dipole and compare resonance with the same step omitted from the current path. |
| [Can we predict a jacket's effect on cut length?](insulated-wires.md) | Check electrostatic energy under refinement, then compare with a measured coated dipole. |
| [What if permittivity varies inside the cube?](dielectric-volumes.md) | Check a graded material using the bare field, then a layered sphere and a lossy block. |
| [Can weak induced currents be trusted?](electrically-small.md) | A driven dipole beside an unpowered loop exposes residual voltage around a closed path. |
| [What if the medium fills all space?](uniform-medium.md) | A shifted vacuum frequency gives an exact lossless control. For loss, compare flux through nested surfaces. |
| [Can a low wire rely on reflected fields?](sommerfeld.md) | Test the proposed spectral subtraction against independent field and power integrals as clearance shrinks. |
| [What happens at a soil crossing?](buried-wires.md) | Establish transmission between separate wires, then compare a monopole and stake with a finite-radius axisymmetric solution. |

The ground studies can proceed independently. A successful calculation
above the soil does not validate a ground stake. Keep each physical
assumption explicit and use the [existing evidence protocol](../../compatibility/validation/log.md#how-to-evaluate-a-change-later)
for withheld cases and measurement uncertainty.
