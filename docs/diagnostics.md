# Checking a numerical result

A 7.1 MHz doublet gives a useful control. NEC-2 reports 100% efficiency
for this lossless antenna. Integrating the pattern gives **1.62 W for
every watt accepted**. The [report](signed-power.md) obtains radiated
power by subtracting losses from input power. The field integral measures
outgoing power independently.

## Power and mesh sensitivity

The two wires run 14 m up from the feed and 10 m out to either side in
free space. The example keeps the 50 mm voltage span fixed.

```python
from necneo import Modern, NEC2, diagnostics
from necneo.design import Point, Voltage, wire

a, b = Point(0, -0.025, 1), Point(0, 0.025, 1)
wires = {
    "left": wire(a, Point(0, -0.025, 15), Point(-10, -0.025, 15), radius=0.001),
    "right": wire(b, Point(0, 0.025, 15), Point(10, 0.025, 15), radius=0.001),
}

def run(method, step):
    return method.solve(wires, Voltage(a, b), frequency_hz=7.1e6, max_length_m=step)

coarse, fine = run(Modern(), 2), run(Modern(), 1)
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
| Modern | 25 | 179.190 | 179.190 | <0.000001 |
| Modern | 49 | 179.208 | 179.208 | <0.000001 |

Raising the angular integration order from 12 to 24 changed all three
power integrals by less than one picowatt. That leaves the NEC-2 excess
unexplained by angular sampling. Modern balances power on both meshes,
yet the finer mesh changes feed impedance by **−0.058 + j0.118 Ω**.
The [wire calculation](how-it-works.md) also checks power locally at the
two bends.

## Which terms enter the power check?

`power_balance` projects an existing solution at two integration orders.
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
| Wire in free space or over a perfect plane | Full sphere or upper hemisphere. Zero ground flux. | Series loads |
| [Surface assembly](assemblies.md) | Free-space pattern or sky plus flux through the ground interface, including waves that decay in air | Metal, jackets and dielectric bodies |
| [Axial dipole](insulation.md) or [monopole](coaxial-feed.md) | Full pattern, including below a finite disk. An infinite conducting plane has zero transmission. | Jacket |

For a wire design over `Soil`, the integral covers the sky alone.
Here `isinstance(p, diagnostics.AirPower)` is true. Use `p.excess_w`,
the upward power minus the input left after load losses. A deficit can
enter the ground. The existing [one-sided check](design.md#check-the-numerical-result-separately)
exposes `minimum_order` and `exceeds_bound`. Inspect `nonpositive_input`
separately. A value of `exceeds_bound=False` alone cannot establish accuracy.

The power terms use the finer rule. `quadrature_change_w` gives the signed
change in total outgoing power and heat. `PowerBalance.component_change_w`
sums absolute changes across radiation, both ground channels and each
dielectric body. Opposing changes can cancel in the total. Increase the
orders if the change matters to the decision. The two orders can also
miss the same narrow lobe. Use positive increasing orders for wires,
2 through 128 for axial and free-space surface solutions, and 6 through
24 for surfaces with a ground spectrum.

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
Modern's [surface solver](assemblies.md), which needs a C++17 compiler.

```python
from necneo import Modern, diagnostics
from necneo.solvers.joint import round_dipole

feeds = tuple(
    round_dipole((-0.15, y, 0), (0.15, y, 0), radius=0.002,
                 span=0.012, m=0, arm=4, parts=2)
    for y in (-0.05, 0.05)
)
pair = Modern().prepare_surfaces(feeds, frequency_hz=380e6)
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

The Python design checks retain PyTorch gradients. Use `torch.no_grad()`
to reduce storage for a forward check. The least conductance can have
a kink where two eigenvalues meet. Keep the [mesh fixed during each
derivative](meshing.md) and check each optimized quantity again after
refinement. A power residual can be small while impedance, gain or feeder
balance still moves. [Measurements](accuracy.md) test the separate question
of whether the physical model represents the antenna.
