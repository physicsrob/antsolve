# How the default solver works

Use the default solver for a new design or a new calculation on an existing deck. Use
[compatibility mode](solver-interface.md#change-one-choice) to reproduce a
historical NEC-2 calculation. The input language, names of wires, feed
locations and requested measurements can stay the same.

Galerkin describes how we test the field equation. The behavior of the solver
also depends on the current near an open end, the potential at a step in
radius, the local mesh at a bend, and how we measure the work of the source.
In Python, `DefaultSolver()` selects this formulation. `Galerkin()` is an alias.
Both report `"default"`.

## What changed the decision

* **Straight wires.** We specified [eight cylinder cases](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/protocol.md)
  before computing their answers. On the middle of three meshes, the largest
  errors against an independent spectral solution were **0.033% in complex
  impedance, 0.0066% in the two complex field samples and 0.010% in radiated
  power**. The corresponding maxima for NEC-2 were 1.51%, 1.47% and 2.89%.
  These are comparisons with a precisely defined wire model.
* **A dipole over ground.** For three heights over a perfect plane and
  the same three heights over soil with `GN 2`, the worst errors were
  0.056% in impedance, 0.055% in the complex field samples and 0.095% in
  air power. The [reference](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/galerkin/earth_reference.md)
  independently accounts for energy entering the soil. After freezing
  the new ground calculation, all [eight additional cases](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#eight-more-predictions)
  at other heights and conductivities also passed.
* **A doublet with two physical feed wires.** On the same 25 requested cuts,
  NEC-2 predicted 162% as much radiation as input power. Antsolve balanced
  total power and reduced the magnitude of the local imbalance around the
  passive bends from 64% to **0.38% of input power**. Antsolve used 72 internal
  wire intervals. We also moved the measuring surfaces and changed the
  wire spacing, frequency, arm lengths and cuts.
* **Stepped tubing.** With the earlier extended kernel, swapping two voltage
  sources could change the measured transfer admittance by 85%. In all 54
  [new tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/evidence/steps.csv), the transfers
  agree to numerical precision. Radiation and source work agree within
  0.0033% on these lossless wires.
* **Design gradients.** Doubling the cuts on a [routed doublet over soil](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#would-a-wider-feed-line-raise-the-resistance)
  changed the complex impedance derivative with respect to line spacing by
  0.0055% with Antsolve and 8.0% with NEC-2. In free space we checked the
  predicted change in resistance against the integrated radiation.
* **Near fields.** For the same solved currents, we compared the electric
  and magnetic fields at [5,808 points](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-fields-from-the-feed-to-the-tip)
  near a dipole, including points 10 µm outside its surface. Antsolve
  integrates current and charge, retaining the wire ends. A separate
  calculation integrates the electric and magnetic fields of infinitesimal
  current elements. The two agreed to better than 10⁻¹⁰ in relative vector
  norm. This tests the projection of line currents in free space.
* **Reception.** In 24 [passive scattering tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#receiving-power)
  the power removed from a plane wave agreed with scattered power plus
  losses to within 0.00081%. These tests use the optical theorem and
  include two elliptical polarizations.
* **Small loops.** All 33 polygons had positive resistance and inductive
  reactance, including after translation. The smallest had a perimeter
  of 0.00001 wavelength. Use absolute errors when a resistance is this small.
* **Measurements.** On six [NBS Yagis](validation.md#how-close-is-the-prediction-to-a-real-antenna)
  the mean absolute gain errors were 0.293 dB for Antsolve and 0.266 dB for
  NEC-2. This set gives neither method a convincing advantage.

The [decision record](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md) gives the
controls, costs, remaining errors and commands to repeat the comparisons.
Both solvers completed the same [87 programs](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md).
In the [RC2 public replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#public-models),
Antsolve completed 190 of 192 unmodified models. Two contained duplicate
conductors. All ten power discrepancies above 1% involved a flagged
surface or an unused frequency card.
The [earlier failure analysis](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/validation/README.md)
describes the previous formulation.

## Checking a change in a design

The [routed doublet](../examples/routed_doublet.py) lets us check a gradient
against a physical law. Remove the soil. For every spacing the real part
of the terminal impedance must equal twice the total radiated power
divided by the squared magnitude of the peak feed current. The wires are
lossless and the drive is at the shack.

At 7.1 MHz, increase the spacing from 100 to 101 mm on the original
49 segments, moving each conductor and its arm out by 0.5 mm. Antsolve
predicts a 0.178 Ω decrease in resistance at the feed. Integrating the
radiation over the sphere gives the same change. NEC-2 gives a 0.517 Ω
increase at the feed and a 0.029 Ω decrease from the radiation. Both
calculations can reproduce their own numerical derivatives. Energy
conservation gives an additional reason to trust the direction of the
change in Antsolve.

The [study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#would-a-wider-feed-line-raise-the-resistance)
repeats the comparison on twice as many cuts and above a perfectly
conducting plane. The example uses soil by default. For that case the
resistance includes power absorbed in the ground.

## What it costs

On one CPU core, [five warmed measurements](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#cost)
gave these median times for the same requested inputs. A solver may add
wire intervals internally. The Yagi objective includes three frequencies.
The last row includes both the objective and all 26 derivatives.

| Calculation | Antsolve | NEC-2 |
| --- | ---: | ---: |
| [Dipole sweep](../examples/dipole_sweep.py), 21 segments | 37 ms | 16 ms |
| [Routed doublet over soil](../examples/routed_doublet.py), 49 segments | 250 ms | 18 ms |
| [Yagi objective](../examples/yagi_rejection.py), 266 segments | 683 ms | 201 ms |
| Yagi objective and gradient | 1.97 s | 0.58 s |

The Yagi gradient used a peak of 2.12 GiB for Antsolve and 0.92 GiB for
NEC-2, including the interpreter and PyTorch. The [same Yagi on four
meshes](yagi.md#changing-the-mesh) shows why a comparison at fixed segment
count doesn’t tell you the cost of reaching a given accuracy.

## Where to check a result

For detached dielectrics or current around a wire, use Antsolve’s
[surface calculation](assemblies.md). It combines circular tubes with
triangle meshes and has its own drive definition and
[validation tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md). See also the
[ground](feeder-site.md) and [insulation](insulation.md) guides. The following
checks apply to the wire and patch methods used by decks.

**Wire contacts in a deck.** To connect a branch, split the main wire
at the tap or give both wires a segment end there. Moving a cut can
otherwise open the circuit. Antsolve reports an unresolved intersection
with the span numbers and location. It preserves the connections made by
`GE`. A second wire occupying the same length of metal is an error even
if its direction or segment count differs. [Tap example](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/robustness/README.md#1-validate-the-circuit-before-solving-it)

**Close parallel conductors.** A wire can carry current along its length.
The model assumes it is uniform around the circumference. At an axis spacing
of two diameters, an open two-wire line gave an impedance about 6% above the
ideal TEM value. At 1.1 diameters it was about 91% high. Increasing the number
of segments did little to reveal the discrepancy. Check the line impedance
independently or use a model that resolves circumferential current.

**A wire terminating on a conducting surface.** Antsolve integrates the current
spreading out from the contact. The [measured box](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-on-a-box)
gave better input admittances than the previous formulation. The radiated
power still exceeded the input by 1.5–4.8% in the attachment controls.
Refine the surface and wire separately. Check impedance against a measurement
when attachment details matter.

**Open surfaces.** Patches need a closed conducting body with outward normals
and nonzero volume. On a [thin reflector](surfaces.md#which-surfaces-work),
the missing power stayed near 43% even as the patch count increased ninefold.
Use a wire grid to model a thin sheet.

Antsolve issues `antsolve.AccuracyWarning` in Python and a warning on
standard error in the CLI. The parallel-wire check includes slightly
tilted conductors (up to 5°) that stay closer than four times the sum of their radii
over their common length.
The patch check can detect some open surfaces but cannot prove closure.
The warnings identify known risks. Other layouts, including sharply bent
wires and finite soil, can also need independent checks.

```python
import warnings
import antsolve

with warnings.catch_warnings():
    warnings.simplefilter("error", antsolve.AccuracyWarning)
    run = antsolve.simulate(deck)
```

**Low wires over soil.** Choose [Sommerfeld ground](ground.md#default-wire-reactions)
when the earth strongly affects the input. At 0.1 wavelength the simpler
`GN 0` reflection approximation missed the model impedance by 12% even
though doubling the cuts changed it by less than 0.01%. Antsolve honors
the ground model in the deck. Ground reflection on patches and point
observations retains the historical approximations.

For a [dipole 70 cm above conducting soil](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/robustness/low-dipole.nec),
`GN 0` predicts 8.742 mW into the upper hemisphere from 4.825 mW of
input. Refining the wire mesh leaves the violation in place. Antsolve
warns about this excess and preserves the requested calculation.

For a passive wire design over soil, Antsolve checks for nonpositive input,
exhausted power after wire losses and excess upward radiation. It warns
at most once about power per solve or deck job. The deck check covers
one ordinary voltage source (`EX 0`) over homogeneous `GN 0` or `GN 2`
ground. It skips networks, active loads, patches, radial screens,
restarts and cliff projections.

A 6 × 12 angular grid screens for excess. Two finer grids must confirm
it. A narrow lobe can escape this screen, and the automatic integration
skips layouts needing more than 96 × 192 directions. For a design
decision, [check both angular orders yourself](design.md#check-the-numerical-result-separately)
with `air_power`.

**Frequency order.** Place `FR` before an action that should use it.
Antsolve warns when an `FR` card follows the final action of a job. A
trailing sweep can leave the antenna running at the
[default frequency](frequency-cards.md), with wires much longer in
wavelengths than intended.

**Feeds and junctions.** Keep the physical span of a source fixed. Change
the cuts near the antenna and the drive separately. A good impedance or
overall power balance can hide an error in a small part of the antenna.
[Measure the local flux](solver-interface.md#shared-measurements-and-mesh-checks)
at both ends of a line. For a system over soil, a far-field integral alone
omits the power absorbed by the earth.

**Optimization.** Choose the mesh before differentiating. Check slopes on
that mesh, then re-evaluate the rounded geometry on fresh cuts and frequencies.
The [Yagi study](yagi.md) also checks the result in Fortran NEC-2. The two
solvers share approximations, so agreement alone cannot predict a particular
built antenna.

Antsolve implements its own wire equations. It makes no claim of equivalence
to NEC-4 or NEC-5. Ground, surface and feed models have their own
[scope and conventions](backend.md#current-scope).
