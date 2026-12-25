# NEC-2 wire fields over ground

Choose the electrical ground with `GN` before the first calculation.
Use `GN 1` for a perfect conductor, `GN 0` for the reflection approximation
or `GN 2` for Sommerfeld ground. A new job without a saved structure starts
in free space. Use `GN -1` to return to free space. The separate
[`GE 1` flag](wire-geometry.md#connections-and-ek) controls connections
at the plane. Keep `GN 2` wires above it.

This 20 m dipole sits about 0.84 m above soil with relative permittivity
13 and conductivity 0.005 S/m. It has a 1 mm radius, 21 segments and a
1 V center feed. At 7.15 MHz, compatibility mode gives a feed impedance
of about **77.5447 + j9.79095 Ω**.

```python
from antsolve.compat import simulate

deck = """CM 20 m horizontal dipole over finite ground
CE
GW 1 21 -10 0 0.838589196 10 0 0.838589196 0.001
GE 1
GN 2 0 0 0 13 0.005
FR 0 1 0 0 7.15
EX 0 1 11 0 1
RP 0 1 1 0 0 0
EN
"""
result = simulate(deck).results[0]
print(result.impedances[0])
```

The three ground modes use the same direct wire field. `GN 1` subtracts the perfect-ground image. `GN 0` first scales its two polarizations by their reflection coefficients. `GN 2` uses the [Sommerfeld/Norton correction](../antsolve/kernels/ground.py) for the electric interaction. Both finite-ground modes use the same infinite-plane reflection in the far field. Their different solved currents still change the pattern.

## How the wire matrix uses the table

In compatibility mode with `GN 2`, EFLD subtracts the image multiplied by (ε − 1)/(ε + 1) for complex relative permittivity ε. It then adds the ground correction to each constant, sine and cosine response. It chooses the treatment by the **squared distance** from the image segment center to the observer, measured in wavelengths before moving the observer by its radius. This test is independent of the `KH` approximation used in the direct and image wire fields.

| Squared distance | Historical calculation |
| --- | --- |
| ≤ 0.95 | SFLDS interpolates the four [SOMNEC components](somnec.md), restores exp(−j 2πr)/r and resolves the Cartesian field. ROM2 integrates over the source segment. EFLD reduces transverse components near the image axis. |
| > 0.95 | GWAVE evaluates the Norton image ray. SFLDS removes the image contribution already represented by EFLD, then applies the lumped current moments. The sine moment is zero. |

ROM2 adapts the interval width independently per segment pair. The three- and five-point tests compare the norms of the constant-current field vectors. The denominator is at least 1% of the magnitude of the direct field minus its scaled image, before projection onto the receiving wire. The selected rule integrates all nine complex components. Reaching 65,536 subdivisions without meeting the historical 10⁻⁴ tolerance issues a warning and retains the five-point estimate.

A low-level `Plan` for `GN 2` represents one frequency. It can reuse a matching grid through `Plan(model, ground_table=table)` or generate one on demand. Geometry batches and derivatives are available at fixed frequency and topology. Derivatives hold the chosen interpolation stencils, quadrature steps and distance branches fixed. Use a new plan to change frequency. The [deck interpreter](somnec.md#table-lifetime) also checks table compatibility across frequency changes and jobs.

## Default wire reactions

For Python designs, pass `ground=Soil(13, 0.005)` and
`ground_model="sommerfeld"` to `solve` or `optimize_mesh`.
Each frequency has its own table. The [design guide](design.md#which-ground-calculation)
covers the two options and derivatives. For decks the `GN` card and
[table lifetime](somnec.md#table-lifetime) still apply.

A `GN 2` card describes a homogeneous half-space. Antsolve uses a
[plane-wave expansion](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/spectrum.md) for
elevated wire pairs. It integrates the actual current along both wires,
including the evanescent waves that can transfer power into soil. Near
the surface, at grazing incidence, at large horizontal separations or
with an explicit `KH`, Antsolve retains the integrated table and Norton
calculation. This choice concerns the wire matrix only. The supplied
table must always match the soil and frequency.

For the table and Norton part of the wire matrix, Antsolve samples both
sides of the wire radius. A [single transverse displacement](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/robustness/soil-gradients.md) could flip
direction when reversing an element, giving a symmetric dipole a
spurious slope. The second sample fades out smoothly as its displaced
ray approaches the ground. An explicit `KH` retains the original
single displacement. This change leaves point fields, `GN 0` and the
NEC-2 calculation alone. It also changes which [saved systems](solver-interface.md#saved-calculations)
can be reused.

A [horizontal dipole at three heights](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#horizontal-dipole-over-ground)
checks impedance, the complex field and air power against a separate
calculation. Use `GN 0` to request the simpler reflection approximation.
Both the approximate soil and the wire mesh can affect the answer.
Compatibility mode retains NEC-2's original treatment for all heights.

## Near fields

For ordinary wires, Antsolve computes direct and image fields from
[current and charge](numerics.md#near-fields-on-a-wire-or-its-extended-axis) before applying the reflection factors
or the soil correction. A point on the extension of the image wire can
still see a magnetic field from the real wire. In compatibility mode the
historical routines project each of the three basis functions separately.
Both solvers use the ground conventions below. The plane-wave calculation
for the wire matrix does not extend to point observations.

`fields(g, abc, points, plan=plan)` accepts physical current coefficients in amperes and Cartesian points in metres. It returns NumPy complex128 arrays in V/m and A/m. The plan supplies `KH`, ordinary or extended wire ends, and the ground mode. The off-wire NEFLD observation radius is zero. For EK observations beyond a wire end, GXX interchanges the two radii when the point lies closer to the wire axis than the source radius.

The two native programs differ on `GN 2` magnetic fields. The input dialect selects this behavior independently of report layout.

| Dialect | NHFLD for GN 2 |
| --- | --- |
| `fixed-bz` | The 1981 listing calls HSFLD and applies simple reflection to the magnetic image. |
| `free` | NEC2DX samples NEFLD at ±0.001 wavelength along each axis. It takes the central-difference curl in wavelength coordinates and multiplies by j 4.2246 × 10⁻⁴. |

The low-level projection defaults to the 1981 method. Pass `dx_ground_h=True` to request the NEC2DX calculation. For grounded models each observation must lie on or above the plane. The [wire observation radius](numerics.md#near-fields-on-a-wire-or-its-extended-axis) is selected separately for each of the six finite-difference samples. In NEC2DX, a GN 2 magnetic observation less than 0.001 wavelength above the plane would put one sample below ground and is rejected.

## Cylindrical fields for RP 1

Use `RP 1` on a voltage-driven wire model to request the electric field
at specified heights and azimuths over a single medium. This deck gives
three heights (1.25, 2.00 and 2.75 m) at each of two azimuths (15° and
52.5°), all at a horizontal distance of 100 m.

```text
CE Cylindrical RP1
GW  1    7  -0.42000  -0.07000   0.30000   0.21000   0.27000   1.24000   0.002
GE
GN  0    0    0    0  13.00000   0.005
FR  0    1    0    0 149.90000  10.
EX  0    1    4    0   1.
RP  1    3    2    0   1.25000  15.00000   0.75000  37.50000 100.
EN
```

Save this as `cylinder.nec` and run `antsolve --compat cylinder.nec`.
The second and third integers count heights and azimuths. A zero count
means one. Leave the fourth integer and F6 at zero. F1 and F2 give
the starting height and azimuth, F3 and F4 the steps and F5 the positive
horizontal distance. Use nonnegative heights. Height varies fastest.
Each frequency gives one grid of 102-column records.

| Columns | Quantity | Units |
| --- | --- | --- |
| 4–12, 15–21, 24–32 | Horizontal radius ρ, azimuth φ, height Z | m, degrees, m |
| 37–47, 50–56 | Eθ magnitude and phase | V/m, degrees |
| 60–70, 73–79 | Eφ magnitude and phase | V/m, degrees |
| 83–93, 96–102 | Radial E magnitude and phase | V/m, degrees |

The radial direction follows the slant range from the origin. At
φ = 15° and Z = 1.25 m the first sample gives Eθ = 2.6900 × 10⁻⁴ V/m
at 11.75°. In Python, take `obs = result.observations[0]` from the
[field calculation](backend.md#field-requests). `obs.points` lists (ρ, φ, Z)
and `obs.values` gives complex (Eθ, Eφ, Er) in V/m in the same order.

For comparison, David Pinion's [TEST299](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/models/free/test299.nec)
uses a horizontal wire 6 m above perfect ground at 540 kHz. At ρ = 1,000 m,
φ = 0° and Z = 1.5 m, both historical programs give
Eθ = 1.2840 × 10⁻⁹ V/m at −17.01°.

The [field kernel](../antsolve/kernels/ground_wave.py) uses slant range
for propagation phase. In free space and on a fresh perfect-ground run
it uses the ordinary space wave divided by range, with Er = 0. It does
the same when the magnitude of the relative ground impedance exceeds
0.5 or the range exceeds 100,000 wavelengths. After a finite-ground solve,
the native program can retain the earlier soil's impedance ratio.
Antsolve rejects `RP 1` after such a switch to `GN 1` in the same job.

At or below both thresholds, `GN 0` and `GN 2` use the same Norton
formulas with separate rays for the wire and its image. The solved
currents can still differ. Zero range is singular. A Norton observation
exactly at a segment center or its image is rejected. Near the horizon
over weak soil the direct and reflected fields can nearly cancel,
reducing relative precision.

The low-level `field(plan, geom, abc, rho, phi, height)` takes one wire
solution with current coefficients in amperes. Its coordinates broadcast.
Use metres for radius and height and **radians** for azimuth in this
function. It returns three complex128 tensors in V/m, ordered Eθ, Eφ, Er.
