# Checking a solved antenna

These optional measurements use the currents and geometry already bound to each solution. They run outside autograd and leave the mesh alone.

```python
from experiments.design import mesh_for, solve
from experiments.design.antennas import dipole
from experiments.design.diagnostics import mesh_change, power_balance, surface_ring

layout = dipole()

def trial(n, parts):
    counts = {"lower": (n,), "upper": (n,)}
    mesh = mesh_for(*layout, counts=counts, drive_parts=parts)
    return solve(*layout, mesh=mesh, frequency_hz=299_792_458)

a, b = trial(10, 1), trial(20, 2)
for s in (a, b):
    balance = power_balance(s)
    print(balance.residual_w.item(), balance.quadrature_change_w.item())
    print(surface_ring(s, wire="upper", leg=0, position_m=0.127 - 0.5 / 42))

change = mesh_change(a, b, azimuth_deg=0, elevation_deg=0)
print(change.drive_parts, change.delta_impedance_ohm.item())
```

The ring stays at z = 0.127 m. The [dipole](../../compatibility/validation/mesh/drive.md) keeps its 0.50/21 m drive width. Splitting the voltage equally across two pieces and doubling the ordinary counts changes impedance by +0.2385 + j1.2418 Ω. The signed power residual moves from −3.565 to −0.836 µW. Holding the drive intact with `trial(20, 1)` gives −248.760 µW on the same ordinary cuts.

* **Power.** For voltage-driven perfect conductors in free space, `residual_w` is integrated far-field power minus signed accepted power. Order *n* uses *n* Gauss–Legendre samples in cos θ and *2n* uniform azimuths. The [integral](../../compatibility/validation/mesh/laws.md) uses both complex rE components before rounding. `quadrature_change_w` is higher minus lower order, by default 24 minus 12. Power entering soil would require additional terms.
* **Surface.** Give a zero-based leg and distance from its start in metres. The [near-field projection](../../compatibility/validation/mesh/thin-wire.md) requires a scalar frequency. Use an interior site on a passive leg. A ball enclosing the ring must clear other legs and the drive. Over GN 0 soil the full ring must be above ground. The axial and circumferential RMS values in V/m are `sqrt(mean(abs(E)**2))` over angles at the nominal radius, using peak phasors. `mean_outward_w_per_m2` averages the outward component of Re(E × H*)/2. Opposing contributions can cancel. All three quantities should vanish on an ideal passive metal surface.
* **Mesh change.** All deltas are second minus first. The named, oriented legs, physical drive endpoints and radii, peak voltage, ground and frequencies must agree exactly. `drive_parts` reports both counts. Complex current, impedance and both complex rE components retain phase. Power and port values follow the input frequency shape. Field values append the broadcast direction shape.

Small changes here cannot establish physical accuracy or choose a refinement. Repeat the measurement at other quadrature orders, ring sample counts and physical locations.
