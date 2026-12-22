# NEC-2, OpenNEC and Antsolve on the same antennas

[Accuracy guide](../../../docs/accuracy.md) · [Antenna results](comparisons.csv) · [Cube scattering](cube.csv) · [Reproduce the study](replay.md)

**What happens when you describe the antenna the laboratory built?**
Give each program the measured dimensions and material properties. OpenNEC
accepts the real wire radius, insulation radius and relative permittivity.
Its choice of equations is part of OpenNEC. A modeler who calculates a
replacement wire or inserts equivalent loads by hand has supplied a
different model. We exclude those substitutions from the solver comparisons.

This distinction applies to Antsolve too. The original comparison at
`bde5a0d` used a metal strip for the block experiment and left the
coated round loop blank. The archived rows here preserve those choices.
The [closed round-wire results](../roundloops/README.md) use the actual
wire diameter in both experiments.
The [dipole beside a sphere](sphere.md) lets us use a round conductor
and a finite dielectric together. The cube scattering experiment
isolates the dielectric part of the solver.

## Read a row

The [antenna CSV](comparisons.csv) has **487 rows** spanning 14 source
labels. A single experiment can supply multiple frequencies, observables,
mesh variants and derived quantities. The 16 metal-box observations
appear twice for the two NEC-5 meshes. The five feeder observations
appear three times for the wire and two tube models. The two cylinder
representations share the same 12 impedance readings.
The [114 sphere map readings](sphere-map.csv) include a second view
of the same two patterns as the 72 polar radii, plus four patterns at
different spacings.

* Filter by `source` and `quantity`. Select one `default_model` and
  `published_model` where there are variants. Read a scalar in `_re`
  or a complex quantity in `_re` and `_im` together. Every row carries
  its own unit. Linear gain is a power ratio. A change in percent uses
  the original value as the denominator.
* `nec2` is Fortran NEC2DX. `ek` enables the built-in extended wire
  kernel in that executable. `opennec` is OpenNEC 2.5.1. `default` is
  the public Antsolve solver. `published` identifies a separate calculation
  read from a graph. A blank prediction means no comparable value.
  Check the model columns and the study notes before interpreting a number.
* A `control` row supplies the physical metal without the unsupported
  material. `_abs_difference` gives the distance to the measurement,
  including for omissions. For the sleeve or block, this distance
  quantifies what the omitted material can cost. It cannot establish
  that a program models that material. A missing result has no error value.
* Average absolute differences within an experiment. The feeder uses the
  root mean square of complex reflection differences. Retain failures,
  including negative resistance on a passive antenna. Never pool units
  or count repeated observations as fresh evidence.

## What the comparisons cover

| Question | Evidence | What to take away |
|---|---|---|
| Does wire insulation move resonance? | [Ohio State dipole, partial sleeve and coated loop](materials.md#wire-insulation) | OpenNEC and Antsolve both capture large shifts. Sampling, source span and segmentation can change which looks closer. |
| What about a separate block? | [Loop with two materials](materials.md#block-inside-a-loop) | The large frequency shift is reproducible with a strip approximation. The conductance differs even when the shift agrees. |
| Can a dielectric change where the beam points? | [A sphere beside a dipole](sphere.md) | At a 10 mm gap Antsolve captures a reversal with frequency. At 20 mm it gets one forward-to-backward difference wrong in sign. |
| Does the isolated solid scatter correctly? | [Cube at 2 GHz](materials.md#a-cube-without-a-wire) | Two co-polarized cuts agree within 1 dB on average. The cross-polarized null is misplaced. The [81 samples](cube.csv) are separate from the antenna CSV. |
| How thick can a tube be? | [Diameter and feed changes](metal.md#cylinders-over-a-screen) | The large flat base is a particularly demanding feed. There is no universal diameter cutoff in these data. |
| What happens at a metal contact? | [Wire on a box](metal.md#wire-on-a-box) | On the recorded meshes Antsolve is closer than either wire program or either published NEC-5 mesh. Conductance improves more than the zero of susceptance. |
| When do the surroundings dominate? | [York rods and liquids](metal.md#finite-screens) | The longest rods give large errors in every infinite-plane model. A change in liquid is easier to predict than absolute impedance. |
| How good is ordinary wire modeling? | [Arrays, range, feed lines, real ground and broadband dipole](metal.md#other-wire-experiments) | Gain, rear rejection and feed impedance can tell quite different stories about the same antenna. |

The [study plan](plan.md) records the selection rules. This is a
retrospective comparison with published data. The [earlier paired
study](../paired/README.md) supplies the original decks and controls.
The [source list](../documents.csv) records the public PDF editions.
The NEC-5 manual used for the box is a local reference. Its hash and
the relevant page are given with the [extraction](manual.py) and the
[measurement reader](../../../compatibility/validation/box_points.py).
