# NEC-2 wire fields over ground

A low horizontal dipole exercises the Sommerfeld table at short separation. This 20 m wire has a 1 mm radius, 21 segments and a 1 V center feed. The calculated impedance is about **77.5447 + j9.79095 Ω**. The [height sweep](../tests/test_ground_kernel.py) uses the heights serialized by the fixed-column examples.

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

For complex relative permittivity ε, EFLD subtracts the image multiplied by (ε − 1)/(ε + 1). It then adds the ground correction to each constant, sine and cosine response. It chooses the treatment by the **squared distance** from the image segment center to the observer, measured in wavelengths before moving the observer by its radius. This test is independent of the `KH` approximation used in the direct and image wire fields.

| Squared distance | Historical calculation |
| --- | --- |
| ≤ 0.95 | SFLDS interpolates the four [SOMNEC components](somnec.md), restores exp(−j 2πr)/r and resolves the Cartesian field. ROM2 integrates over the source segment. EFLD reduces transverse components near the image axis. |
| > 0.95 | GWAVE evaluates the Norton image ray. SFLDS removes the image contribution already represented by EFLD, then applies the lumped current moments. The sine moment is zero. |

ROM2 adapts the interval width independently per segment pair. The three- and five-point tests compare the norms of the constant-current field vectors. The denominator is at least 1% of the magnitude of the direct field minus its scaled image, before projection onto the receiving wire. The selected rule integrates all nine complex components. Reaching 65,536 subdivisions without meeting the historical 10⁻⁴ tolerance issues a warning and retains the five-point estimate.

A low-level `Plan` for `GN 2` represents one frequency. It can reuse a matching grid through `Plan(model, ground_table=table)` or generate one on demand. Geometry batches and derivatives are available at fixed frequency and topology. Derivatives follow the chosen interpolation stencils, quadrature steps and distance branches. They do not differentiate through the discrete selections. The [offline controls](../tests/test_ground_kernel.py) compare resistance derivatives with central differences for a height shift and for scaling both radii of an oblique EK pair. Use a new plan to change frequency. The [deck interpreter](somnec.md#table-lifetime) also checks table compatibility across frequency changes and jobs.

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
NEC-2 calculation alone. It also changes which [saved systems](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/checkpoints.md#which-file-belongs-to-which-solver)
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

## Native comparisons

The [diagnostic replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_ground_kernel_trace.py) exercised both the [January 1981 build](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/README.md) and [NEC2DX](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/fortran/README.md). It used the 22 runnable GN 2 wire deck and profile combinations in the development inventory, including the 1,066-segment reflector in NEC2DX. The 1981 build cannot accept that many segments. The free-field reader cannot safely accept one token in the vertical dipole. Both remain guarded. Twelve additional designs or soil variations ran in each profile. These include a GN 2 adaptation of manual example 3, a low horizontal dipole, oblique wires, an EK bend and a geometry straddling the interpolation cutoff.

All 46 wire runs passed. They covered 1,158,613 observer/source pairs and 85,560 radiation-pattern directions. The replay uses a native grid for the bare interactions, then generates a grid inside the backend for the full solve and pattern. Each diagnostic executable must preserve its ordinary listing after timing normalization.

| Quantity | Largest discrepancy |
| --- | ---: |
| Bare interactions, relative norm | 1.20 × 10⁻¹⁴ |
| Assembled matrix, relative norm | 8.36 × 10⁻¹³ |
| Segment currents, relative norm | 1.91 × 10⁻¹¹ |
| Complex far field, relative norm | 1.91 × 10⁻¹¹ |
| Feed impedance, absolute | 9.90 × 10⁻¹⁰ Ω |

The trace gates are 10⁻⁸ relative in vector or Frobenius norm and 10⁻⁶ Ω absolute at the feed. A separate set of 40 near-field runs covered 264 locations, each with electric and magnetic vectors. These compare against printed magnitudes and phases. Both profiles passed. The largest relative vector errors were 6.86 × 10⁻⁵ for E and 7.93 × 10⁻⁵ for H, within the 10⁻⁴ gate. The replay also checks magnitudes to 5 × 10⁻⁵ relative and phases to 0.00501° for components above 10⁻⁸ of the table maximum. These are compatibility checks. The same geometry may appear several times, so the run counts do not measure independent model coverage or physical accuracy.

## Local checks

```sh
python -m unittest tests.test_ground_kernel tests.test_solver_spectrum tests.test_solver_ground_reflection
```
