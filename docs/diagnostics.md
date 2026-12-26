# Checking a numerical result

A 7.1 MHz doublet gives a useful control. NEC-2 reports 100% efficiency
for this lossless antenna. Integrating the pattern gives **1.62 W for
every watt accepted**. The [report](normalized-reports.md#signed-power) obtains radiated
power by subtracting losses from input power. The field integral measures
outgoing power independently.

## Power and mesh sensitivity

The two wires run 14 m up from the feed and 10 m out to either side in
free space. The example keeps the 50 mm voltage span fixed.

```python
from antsolve import DefaultSolver, NEC2, diagnostics
from antsolve.design import Point, Voltage, wire

a, b = Point(0, -0.025, 1), Point(0, 0.025, 1)
wires = {
    "left": wire(a, Point(0, -0.025, 15), Point(-10, -0.025, 15), radius=0.001),
    "right": wire(b, Point(0, 0.025, 15), Point(10, 0.025, 15), radius=0.001),
}

def run(method, step):
    return method.solve(wires, Voltage(a, b), frequency_hz=7.1e6, max_length_m=step)

coarse, fine = run(DefaultSolver(), 2), run(DefaultSolver(), 1)
for state in (run(NEC2(), 2), coarse, fine):
    p = diagnostics.power_balance(state, orders=(12, 24))
    print(state.solver, state.mesh.segment_count, p.accepted_w.item(),
          p.radiated_w.item(), p.residual_w.item(), p.component_change_w.item())

z = diagnostics.change(coarse.impedance_ohm, fine.impedance_ohm)
print("Change at the feed in ohms", z.delta.item())
```

| Solver | Requested segments | Accepted (µW) | Radiated (µW) | Excess (µW) |
| --- | ---: | ---: | ---: | ---: |
| NEC-2 | 25 | 114.620 | 185.761 | +71.141 |
| Antsolve | 25 | 179.190 | 179.190 | <0.000001 |
| Antsolve | 49 | 179.208 | 179.208 | <0.000001 |

Raising the angular integration order from 12 to 24 changed all three
power integrals by less than one picowatt. That leaves the NEC-2 excess
unexplained by angular sampling. Antsolve balances power on both meshes,
yet the finer mesh changes feed impedance by **−0.058 + j0.118 Ω**.
The [wire calculation](how-it-works.md) also checks power locally at the
two bends.

## Integrate a deck pattern

A deck with a complete `RP 0` pattern already contains enough
information to do the radiation integral. The example below uses
the same doublet as the Python design. It requests a 6° grid and
suppresses the individual rows in the listing. The archived NEC-2
comparison used a 2° grid. To reproduce that sampling, use
`RP 0 91 181 1002 0 0 2 2`.

```python
from antsolve import DefaultSolver, NEC2, diagnostics

deck = """CE Doublet in free space
GW 1 5 0 -.025 15 -10 -.025 15 .001
GW 2 5 0 .025 15 10 .025 15 .001
GW 3 7 0 -.025 1 0 -.025 15 .001
GW 4 7 0 .025 1 0 .025 15 .001
GW 5 1 0 -.025 1 0 .025 1 .001
GE
FR 0 1 0 0 7.1
EX 0 5 1 0 1
RP 0 31 61 1002 0 0 6 6
EN
"""
for method in (NEC2(), DefaultSolver()):
    (result,) = method.simulate(deck).results
    budget = diagnostics.pattern_power(result)
    print(result.solver, budget.radiated_w / budget.accepted_w)
```

The ratios are 1.621 and 1.000. The check integrates both complex
polarizations as |rE|²/(2η) over solid angle, using the same impedance
of free space as the deck report. Range, directive gain and printed
decibels have no effect. `budget.dissipated_w` includes both structure
and network losses. This calculation reuses the stored fields and
leaves the listing unchanged.

* Cover all 360° of azimuth. Either include the repeated meridian or
  finish one step short. Include both poles in free space, or cover
  zenith to horizon over ground. A vertical cut alone leaves the
  azimuthal dependence unknown. For several observations, pass the
  zero-based position in `result.observations` as `observation=`.
* For a nested check use even interval counts, at least four in theta
  and eight in phi. Start finer for electrically large structures.
  `quadrature_change_w` compares the full result with a coarser subset.
  The integration averages over azimuth, then uses Clenshaw–Curtis
  weights in cos(theta). Check a finer pattern if both grids might
  have missed the same lobe.
* In free space and over a perfect conductor, `residual_w` is outward
  power plus dissipation minus accepted power. Over soil `sky_only` is
  true and `residual_w` is unavailable. Use `excess_w` for the one-sided
  check. A negative value allows for power entering the soil. Deck
  results are numerical snapshots with scalar values in watts.

### A small residual on a straight wire

At 300 MHz, a 480 mm dipole of 1 mm radius in free space gives a
small positive residual with the default solver. Use nine equal
segments with a 1 V drive and a 10 Ω resistor on segment 5. Radiation
plus resistor loss exceeds accepted power by about eight parts per
million of radiated power. Halving the angular step leaves that
fraction unchanged. Halving the wire radius cuts it by a factor of four.

The reduced wire equation evaluates a line source at a displacement
of one radius. For this single straight wire the effect on real work
can be calculated independently. An outgoing plane wave at angle θ
to the wire picks up a phase across that displacement. Averaging the
phase factor around the wire gives J₀(ka sin θ), with radius a and
wavenumber k. The work integral contains one such factor. The far
field of the line on its own has none. Including that factor in a
separate check recovers the electrical work to within a picowatt.
The reported radiation integral always uses the actual far field.
This explanation applies to the collinear control. It cannot justify
a large power discrepancy at a bend.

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

## Where to check a result

Inspect unresolved intersections before trusting a deck. A branch
connects where both wires have a segment end. A crossing between
nodes stays open. The default solver rejects two spans occupying the
same length of metal. The [topology guide](wire-geometry.md#connections-and-ek)
explains the connection tolerance.

In the CLI, warnings go to standard error. In Python you can turn
`AccuracyWarning` into an exception. The following example reuses the `deck` from the pattern check.

```python
import warnings
import antsolve

with warnings.catch_warnings():
    warnings.simplefilter("error", antsolve.AccuracyWarning)
    run = antsolve.simulate(deck)
```

The close-wire warning includes conductors within 5° of parallel
that stay closer than four times the sum of their radii over the
overlap. The [patch checks](surfaces.md#which-surfaces-work) can
identify some open surfaces. Neither check certifies the rest of the
geometry. Check [fields close to a wire](numerics.md#near-fields-on-a-wire-or-its-extended-axis)
against the observation-radius rule before interpreting a sharp jump.

### Low wires over soil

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

## Which terms enter the power check?

With `from antsolve import diagnostics`, `p = diagnostics.power_balance(state)`
integrates the fields at two orders and retains PyTorch gradients.
It leaves the drive, mesh and solved currents alone. For a driven antenna
with a complete power budget, the signed residual in watts is

```text
residual_w = radiated_w + ground_w + dissipated_w - accepted_w
```

`accepted_w` sums the signed work of all feeds. With peak phasors each
contributes ½ Re(V I*). Check `nonpositive_input` before dividing by the
total. A feed can receive power from another feed.

| Python solution | Radiation and ground | Dissipation |
| --- | --- | --- |
| Wire in free space or over a perfect plane | Full sphere or upper hemisphere. Zero ground flux. | Series loads and any dielectric solids |
| [Surface assembly](assemblies.md) | Free-space pattern or sky plus flux through the ground interface, including waves that decay in air | Metal, jackets and dielectric bodies |
| [Axial dipole](insulation.md) or [monopole](coaxial-feed.md) | Full pattern, including below a finite disk. An infinite conducting plane has zero transmission. | Jacket |

For a wire design over `Soil`, the integral covers the sky alone.
The result is a `diagnostics.AirPower`. Use `p.excess_w`,
the upward power minus the input left after load losses. A deficit can
enter the ground. The existing [one-sided check](design.md#check-the-numerical-result-separately)
exposes `minimum_order` and `exceeds_bound`. Inspect `nonpositive_input`
separately. A value of `exceeds_bound=False` alone cannot establish accuracy.

The power terms use the finer rule. `quadrature_change_w` gives the signed
change in total outgoing power and heat. `PowerBalance.component_change_w`
sums absolute changes across radiation, both ground channels and each
dielectric body. Opposing changes can cancel in the total. For two equal
thin dipoles driven in phase 5.25 wavelengths apart, rotating the pair
can swing the apparent power error at order 16 from +18% to −31% through
angular sampling alone, with the currents still conserving power.

Omit `orders` to use the defaults below. Read the field orders from
`p.orders`. The wire checks in `antsolve.design.diagnostics` use the same
grids as the shared diagnostics.

* For wires in free space or over a perfect plane, free-space surfaces
  and surfaces with explicit image currents, the base order is
  $n=\max(16,\lceil(1.09 kD+19)/2\rceil)$. Here $D$ is the source
  bounding box diagonal including images and $k$ is the largest wave
  number in the sweep. The check uses `(n - 4, min(n + 8, 128))`.
  Free-space `radiated_power_w()` and surface `radiated_power()` in
  these cases use $n$. Standalone dielectric heat integrals use each
  solid's own size in surface assemblies and the largest solid in
  wire designs.
* For wires over `Soil`, the finer order is at least 24 and covers the
  largest `minimum_order` in the sweep, $\lceil20+kD\rceil$ using the
  wire paths and their images. The coarser order is half that, rounded
  down. Check convergence near the horizon where reflection can vary
  rapidly. Both grids can miss the same narrow lobe.
* Axial solutions and surface ground spectra keep `(12, 24)` for fields
  and order 16 for `radiated_power()` or surface `power_split()`.
  With a ground spectrum, including a perfect plane at finite clearance,
  the check sizes dielectric heat separately using the largest solid.
  `p.heat_orders` gives that pair only when it differs from `p.orders`.

If the automatic base order or soil minimum exceeds 128, Antsolve
raises an error. Check convergence by increasing `order` for a single
integral or `orders` for a balance. An explicit pair such as
`orders=(12, 24)` fixes both field and heat grids across a gradient
comparison. Use increasing positive integers. Single integrals and
balances take orders 2 through 128, with two exceptions. Wire balances
without solids allow any increasing positive pair. Surface ground
spectra require 6 through 24 for field integrals and balances.

A receiving surface illuminated by a plane wave has an external supply
of energy. The driven power check rejects it. For local heat in a driven
assembly inspect `conductor_losses`, `jacket_losses` and
`absorbed_powers(order=24)` on the surface solution. A sum can hide
negative values on individual bodies. Check local energy flow with
[box flux](dielectrics.md#account-for-the-power).

## Port reciprocity, passivity and symmetry

Here two identical parallel conductors have feeds pointing in the same
direction. Each column of the admittance matrix gives both currents
when one feed sees 1 V and the other is shorted. This example uses
Antsolve's [surface solver](assemblies.md), which needs Linux or macOS
and a C++17 compiler.

```python
from antsolve import DefaultSolver, diagnostics
from antsolve.solvers.joint import round_dipole

feeds = tuple(
    round_dipole((-0.15, y, 0), (0.15, y, 0), radius=0.002,
                 span=0.012, m=0, arm=4, parts=2)
    for y in (-0.05, 0.05)
)
pair = DefaultSolver().prepare_surfaces(feeds, frequency_hz=380e6)
Y = pair.admittance_matrix()
print("Maximum transfer discrepancy in S", diagnostics.reciprocity(Y).max_abs.item())
print("Minimum conductance in S", diagnostics.minimum_conductance_s(Y).item())

current = Y[:, 0] - Y[:, 1]
odd = diagnostics.symmetry(current[0], current[1], parity="odd")
print("Sum of signed currents in A", odd.delta.item())
```

This pair gives a minimum conductance of **0.337 mS**. The transfer
discrepancy is below 1 pS and the sum of the opposing currents is
below 1 pA.

- **Reciprocity** compares each complex transfer term with its transpose
  partner in siemens or ohms. Use consistent reference planes and current
  orientations. The surface equation enforces some symmetries during
  assembly, so a tiny difference alone gives limited evidence. One
  independent check compares a transmitting field with the short-circuit
  current under a plane wave from the same direction.
- **Passivity** requires the Hermitian part of Y, (Y + Yᴴ)/2, to have
  nonnegative eigenvalues. With peak voltages whose squared magnitudes
  sum to 1 V², half the least conductance gives the minimum accepted
  watts across *all* drives. Two positive diagonal conductances can hide
  an active combination. Check the scale of a negative value against
  roundoff and mesh sensitivity. This checks terminal work at the given
  frequency, leaving local heat and other frequencies untested.
- **Reflection** swaps these conductors and reverses the drive.
  The signed currents should sum to zero. Choose `parity="even"` for
  equal phasors and `"odd"` for opposite ones. A wall beside one wire
  breaks the symmetry. A nonzero sum there can be physical.

## Comparing the quantity you intend to use

`change`, `symmetry` and `reciprocity` return a `Difference` with signed
`delta` at every sample and `max_abs` across all samples. Use the same
units, frequencies, sites and coordinate frame. The functions reject
shape mismatches and preserve complex phase. For wire designs the
[separate mesh comparison](design.md#check-the-numerical-result-separately)
can also verify that geometry, loads and drive agree. For a relative magnitude
supply one positive reference in the same units, such as
`z.relative_to(50)` for a 50 Ω system. Normalize a pattern change to a
specified field scale to avoid division by a local null.

The wire checks in `antsolve.design.diagnostics` detach their results.
There, `power_balance` requires free space or a perfect plane. Use
`air_power` over soil. For a forward check with the shared diagnostics,
`torch.no_grad()` reduces storage. The least conductance can have
a kink where two eigenvalues meet. Keep the [mesh fixed during each
derivative](meshing.md) and check each optimized quantity again after
refinement. A power residual can be small while impedance, gain or feeder
balance still moves. [Measurements](accuracy.md) test the separate question
of whether the physical model represents the antenna.
