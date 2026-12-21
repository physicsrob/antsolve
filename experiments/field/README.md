# Where does the power go?

An antenna can satisfy a global energy balance and still give a poor
prediction of what happens when you move a wire or change a material.
We tested three situations where the *change* is easy to miss.

| Design question | Installed method | Independent calculation |
| --- | --- | --- |
| [How much of a watt reaches the soil?](soil/README.md) | Integrate reflected plane waves and transmitted power above a half-space | [Build the reflected interaction from spatial fields](reference/README.md) |
| [What does a finite wall beside the feeder change?](panel/README.md) | Solve for electric and magnetic currents on the wall and current on the wire | [Solve for the electric field inside the wall](slab/README.md) |
| [Can the wire touch its insulation?](insulated/README.md) | Solve the axisymmetric field through the metal gap, air and plastic | [Solve integral equations on the interfaces and check inward flux](jacket/README.md) |

Try the [feeder examples](../../docs/feeder-site.md) or the
[insulated dipole](../../docs/insulation.md). For the basic idea,
[follow the signal from the transmitter](../../docs/how-it-works.md).
The optional methods in these studies belong to the Modern Python API.
A NEC-2 input file retains the wire and patch model selected for its run.

## What would count as a failure?

For each comparison, specify the metal and dielectric boundaries, feed
distribution, voltage, phase origin, materials and observation directions.
Set accuracy targets for the measured difference itself. Then change the
resolution of each calculation separately. A small discrepancy between two
unresolved calculations would be inconclusive.

* [Ground rules](reference/protocol.md) include the complex field at
  fixed voltage and at fixed accepted power. Moving the assembly up
  and moving just the mast sideways are different derivatives.
* [Wall rules](slab/protocol.md) keep voltage fixed. Compare both field
  polarizations, impedance change, wall displacement derivative and
  dielectric heating. [Repeat over soil](panel_ground/README.md)
  with the same ground present in both measurements.
* [Jacket rules](jacket/protocol.md) include the heat inside a finite
  sleeve, complex input impedance, radiation, a complex field and the
  derivative with respect to the real part of permittivity.

The field predictions and their independent comparisons were recorded
separately before exchange. The independent three-dimensional studies
share earlier conductor assumptions and benchmarks. They change the
description of the *environment*. For the dipole, both descriptions
use the same symmetry and impressed current. Agreement measures
numerical consistency within the stated models. It cannot quantify
the error of a particular physical feed, material sample or installation.

## Tests behind the comparisons

| Part | How to challenge it |
| --- | --- |
| [Reflected spectrum](spectrum/README.md) | Integrate point fields and both spatial derivatives on a different contour. Include nearly matched air and lossless dielectric. |
| [Current transforms](modes/README.md) | Compare circular and triangular currents against independent integration of individual waves. |
| [Reflected reactions](reflection/README.md) | Reverse the source and receiver, compare with images, and move both bodies together. |
| [Power split](sky/README.md) | Independently integrate upward radiation and both kinds of transmission. Drop the evanescent part deliberately. |
| [Local fields on the feeder](local/README.md) | Approach an artificial cut from the air and compare the field with the prediction from surface charge. Check omitted angular modes separately. |
| [Wall mesh](wall/README.md) | Use an ideal two-wire field with an analytic first variation. Move cuts across the face without changing its size. |
| [Low-frequency failure](low/README.md) | Separate a spurious static magnetic interaction from inadequate spatial resolution. The correction remains a research calculation. |
| [Insulation and resonance](axial/README.md) | Change where the dielectric ends, then check the crossing, loss and gradients. |
| [Feed work](gap/README.md) | Change the current radius at fixed gap. Compare work with a second integral around the source. |
| [Far field](flux/README.md) | Test amplitude and phase independently. Keep a small collar in the mesh and replace it with air. |

## Replay

Run `make check-field-evidence` in the checkout. It checks the saved
records, including controls that should give an unacceptable answer,
without importing a numerical solver. Use `python -S -m experiments.field.check --verbose`
to see each table. The study pages describe numerical regeneration.
`make test-joint` and `make test-axial` exercise the actual package.
The three-dimensional solver needs a C++17 compiler. The dipole calculation
uses only the package runtime dependencies.

Earlier studies cover [the two solver choices](../solvers/README.md),
[smooth bends](../bends/README.md), [the original dielectric controls](../joint/README.md)
and [interactions between several bodies](../assembly/README.md).
