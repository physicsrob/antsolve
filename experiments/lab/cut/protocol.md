# A measurement that would distinguish jacket loading from a fixed feed error

This is a proposed physical test. We have no measured data for it.
Keep the old plots out of the test. Make a new, explicitly specified
monopole with a fixed launch and strip the jacket from the **free end**.
The metal and all connections are to stay in place throughout.

## Prediction before measurement

Use a conducting disk of radius 300 mm, zero thickness in the model,
with the coaxial mouth flush at its centre. A 101.6 mm high metal
pin has radius 0.3175 mm. It continues from a uniform coax with inner
wall radius 1.8542 mm and outer shield radius 2.5 mm. Extend the outer
shield straight back below the disk to the radiation boundary. The
cable dielectric and the jacket are continuous, with outer jacket
radius 1.8542 mm, real relative permittivity 2.3 and no air layer.
All conductors are perfect. Report actual **monopole** reflection,
referenced to 50 Ω at the aperture. The launch line has its own
characteristic impedance.

Leave 0, 4, 12, 32 and 72 mm of bare metal at the top. Record the complex
reflection coefficient at **600, 635, 675 and 700 MHz** in each state.
Use the same temperature, cable routing, contacts, environment and
calibration throughout. Before irreversible stripping, repeat sweeps with
the same handling but without cutting. Repeat at each step. Save raw
complex data on a denser sweep as well. Measure the actual dimensions,
cut shape, material properties, temperature, and calibration and cable
details. A cut that moves the pin, changes its diameter, or leaves an
air gap requires a separate model.

## Checks on the simulations

Use the same aperture and finite disk equations as the [screen
study](../screen/README.md), with a new dielectric end. At 635 MHz
check every geometry on a second mesh. For 0, 4 and 72 mm, compare
the infinite-screen controls there with the separate mesh used in
the [coax study](../coax/README.md). Require relative power discrepancies
below 0.003 and complex reflection changes below 0.002 for both checks.
Check all of these before interpreting the result. Keep any misses.

## Separate a fixed fixture from a change in the antenna

Compare absolute calibrated reflection first. Also at each frequency form
the complex cross ratio of the responses for 0, 12, 72 and 4 mm, then
0, 12, 72 and 32 mm. The first three states are references. This checks
whether a common linear one-port measurement error could map the model
to both remaining states. It assumes a separate, fixed single-mode
linear error network at each frequency. Radiation that interacts with
the cable, the operator or the fixture can violate that assumption.

Use synthetic transformations to check invariance. Assess conditioning
using an illustrative absolute complex reflection reading radius of 0.001.
Keep the calibrated measurements and obtain actual uncertainty bounds
from metrology before any physical comparison. No agreement threshold for
a future instrument is set by these simulations.
