# Checking a solved antenna

The installed `antsolve.design.diagnostics` functions use the currents and geometry already bound to each solution. They run outside autograd and leave the mesh alone.

```python
from antsolve.design import mesh_for, solve
from experiments.design.antennas import dipole
from antsolve.design.diagnostics import mesh_change, power_balance, surface_ring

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
* **Mesh change.** All deltas are second minus first. The named, oriented legs, physical drive endpoints and radii, peak voltage, ground and frequencies must agree exactly. `before_mesh`, `after_mesh` and `drive_parts` identify the cuts. The comparison records `frequency_hz`, `azimuth_deg` and `elevation_deg`. Complex current, impedance and both complex rE components retain phase. Power and port values follow the input frequency shape. Fields and linear `delta_gain` append the broadcast direction shape. Any nonpositive accepted power leaves `delta_gain` unavailable for that comparison.

Small changes here cannot establish physical accuracy or choose a refinement. Repeat the measurement at other quadrature orders, ring sample counts and physical locations.

## What a mesh study can establish

**A small change in impedance can coexist with a large power imbalance.** This follow-up uses the [straight 14 m feeder](../../compatibility/validation/ladder.py) on a lossless doublet in free space at 7.1 MHz. Each arm is 10 m. The terminals stay 10 cm apart with a total of 1 V peak between them. The [station example](README.md#what-will-the-tuner-see) has a different route and includes soil.

| Total segments | Drive parts | Shack impedance (Ω) | Integrated far power / accepted power |
| ---: | ---: | ---: | ---: |
| 481 | 1 | 364.73 − j1159.48 | 94.63% |
| 965 | 1 | 367.91 − j1167.07 | 93.85% |
| 1,921 | 1 | 369.37 − j1170.12 | 93.48% |
| 1,924 | 4 | 353.08 − j1115.39 | 98.30% |

With one intact drive, the successive impedance changes were 0.67% and 0.28%, using `abs(Znew − Zold) / abs(Znew)`. Both cleared an illustrative 1% threshold. The power deficit grew to 6.52%.

Two separate checks used the 1,921-segment run as their reference, dividing each absolute impedance change by the magnitude of that run's impedance.

* **Move the ordinary cuts.** On each arm and feeder leg of length L with n segments, use interior length L/(n−1) and half that length at the two ends. Keep the segment count and voltage span unchanged. The [direct wire model](../../compatibility/validation/ladder.py) gave 370.81 − j1173.83 Ω, a 0.32% change.
* **Subdivide the drive.** Keep the ordinary cuts uniform. Put 0.25 V on each quarter of the same span. The last row differs by 4.65%. This changes the numerical representation of the source. The smaller imbalance leaves the physical accuracy of the impedance open.

For a [mesh study](../../docs/architecture-review.md#separating-mesh-optimization-from-antenna-design) that tests these variations, the 1% impedance request remains unresolved. Keep the individual comparisons visible. These measurements exercise short segments and supply no general stopping tolerance.

To reproduce the four table rows, run this example from the checkout with one numerical thread.

```python
from antsolve.design import Point, Voltage, mesh_for, solve, wire
from antsolve.design.diagnostics import power_balance

a, b = Point(0, -0.05, 1), Point(0, 0.05, 1)
wires = {
    "left": wire(a, Point(0, -0.05, 15), Point(-10, -0.05, 15), radius=0.001),
    "right": wire(b, Point(0, 0.05, 15), Point(10, 0.05, 15), radius=0.001),
}
drive = Voltage(a, b)
for arm, line, parts in [(100, 140, 1), (201, 281, 1), (400, 560, 1), (400, 560, 4)]:
    counts = {name: (line, arm) for name in wires}
    mesh = mesh_for(wires, drive, counts=counts, drive_parts=parts)
    s = solve(wires, drive, frequency_hz=7.1e6, mesh=mesh)
    p = power_balance(s)
    print(len(mesh.segments), s.impedance_ohm.item(), (100 * p.far_w / p.accepted_w).item())
```
