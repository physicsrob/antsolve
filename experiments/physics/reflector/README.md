# A driven wire and a thin reflector

At 300 MHz the [Gray-Hoverman example](../../../compatibility/acceptance/evidence/phase3/qualification/audit.json#L1185)
radiates **100.015%** of accepted power with the mixed electric-field equation,
up from [56.58% with Antsolve's magnetic patch tests](../../solvers/default/README.md#open-reflector).
The wire equation and feed are unchanged. This experiment lives outside both shipped solvers.

## What changed

The [NEC-2 guide](https://www.nec2.org/part_3/secii.html) restricts its magnetic
patch equation to closed surfaces enclosing volume. On this flat sheet every
other panel's magnetic field is normal to the sheet. Its tangential tests miss
the mutual interaction, as the [surface design note](../../../research/physics/conducting-surfaces.md)
explains. A finer flat mesh has the same problem.

[The prototype](model.py) retains Antsolve's integrated wire block, actual sinusoidal
basis and mean-current port. On the plate it uses the
[triangle EFIE](../../bends/rwg.py) with [Rao–Wilton–Glisson functions](https://doi.org/10.1109/TAP.1982.1142818).
Interior edges carry signed amperes. No current crosses the free rim.
[Zhang et al., §2.2](https://www.jpier.org/ac_api/download.php?id=0308112#page=5)
describe the electric potentials of combined line and surface currents.
Here, integrating the scalar potential by parts gives the mutual impedance

$$
C_{ij}=\frac{j\eta}{4\pi k}\int_L\int_S
\left[k^2 f_i\hat t\cdot g_j - f_i'\nabla_s\cdot g_j\right]
\frac{e^{-jkR}}{R}\,dS\,ds.
$$

The wire current $f_i$ vanishes at open tips and balances at junctions.
The normal flux of $g_j$ cancels on shared edges. Those conditions remove boundary
terms. Both objects test the electric field. For peak phasors with $e^{j\omega t}$,

$$
Zx=\begin{bmatrix}Z_w&C\\C^T&Z_s\end{bmatrix}x=v,
\qquad I=v^T x,\qquad Z_\mathrm{in}=1/I
$$

for a 1 V drive. Distances are in metres, $c=299.8$ Mm/s and $\eta=376.73$ Ω.
A rigid displacement $d$ of the plate changes only $C$. The experiment
differentiates the Green function under the integral and evaluates
$\partial_d Z_\mathrm{in}=2x_w^T (\partial_d C)x_s/I^2$.

## Where the power goes

The [public run](public.csv) checks the archived input hash, keeps all 301
wire intervals at the first frequency, and replaces the SM/SC rectangle
with the same 0.8 × 1 m footprint, 0.10 m behind the wires. Each graded
cell has two triangles. The table compares both complex far-field components
over the sphere for the same drive, relative to the 24 × 24 calculation.

| Cells per side | Feed impedance, Ω | Radiation / accepted | Relative field difference |
| ---: | ---: | ---: | ---: |
| Bare wire | 64.744 − j1.449 | 100.0027% | — |
| 8 | 9.577 − j35.682 | 100.0146% | 6.68% |
| 12 | 9.314 − j37.076 | 100.0149% | 1.46% |
| 16 | 9.239 − j37.082 | 100.0150% | 0.68% |
| 20 | 9.204 − j37.120 | 100.0150% | 0.24% |
| 24 | 9.186 − j37.142 | 100.0151% | reference |

At 16 × 16 the independently integrated far fields give 18.464 mW from
the driven wires, 10.493 mW from the induced sheet current and **−25.793 mW
of interference**. Together they radiate 3.163645 mW against 3.163171 mW
at the port. Comparing each term with its matrix work localizes the
0.474 µW discrepancy to the wire block. Both other discrepancies are below
$4\times10^{-14}$ W. Removing the sheet's feedback to the wire while
retaining its radiation drops the ratio to 18.13%.

The [independent checks](public-audit.csv) use full dyadic fields from currents
alone. Testing in opposite directions at quadrature orders 6 and 7 gives a
relative Frobenius difference of $1.0\times10^{-6}$ before enforcing symmetry.
Real Poynting flux through a 1.2 m sphere agrees with far radiation within
$6.1\times10^{-10}$ relative. Increasing spacing gives
$185.78+j331.73$ Ω/m. Centered differences at ±0.25 mm agree to 3.9 ppm.

Doubling the wire subdivisions changes the 16 × 16 impedance by 0.0055 Ω.
Switching to a uniform sheet grid changes it by 0.28 Ω.
On the [shared dipole fixture](../../../research/physics/first-experiment.md),
the [same 16 × 16 grid](dipole.csv) gives 39.811 + j92.122 Ω.
The [spacing derivative](dipole-audit.csv) is 517.98 + j306.61 Ω/m.

## A gradient can have the wrong sign even when power balances

Move that dipole's plate to 15 mm from the wire axis. At fixed mutual
quadrature order 10 per coordinate, the reactance slope in Ω/m depends strongly on where
the triangles fall.

| Cuts per axis | [Graded toward the rim](gap-mesh.csv) | [Also graded under the wire](gap-focus.csv) |
| ---: | ---: | ---: |
| 16 | −16 | +825 |
| 24 | +367 | +828 |

All four runs radiate 100.19% of accepted power. On an [8 × 8 grid](gap.csv)
raising quadrature order from 10 to 14 changes the complex slope by just
0.005%, leaving its imaginary part near −494 Ω/m. Clustering transverse
coordinates under the dipole with $u\mapsto u|u|$ gives +824 Ω/m even
at 12 × 12. The [resolved circular tube](../clearance/README.md) gives
+833.5 Ω/m and identifies the missing current under the wire.

Use separate checks for power, complex fields and mesh sensitivity of the
quantity being optimized. The [follow-up](../clearance/README.md)
refines near the projected wire and rim independently and compares
with the [all-triangle fixture](../plate/).
This dense CPU experiment assumes separated objects in free space.
It supplies a manual translation derivative only. Welded junctions,
touching supports and general close-pair quadrature remain open.

## Reproduce

From the checkout root, use NumPy, SciPy, PyTorch and a C++17 compiler with
OpenMP. Only the public run needs the staged compatibility archive.
The [source registration](../../../compatibility/acceptance/evidence/phase3/qualification/selection.json#L479)
identifies the external xnec2c package.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=.build/reflector
python -m experiments.physics.reflector.study --check
python -m experiments.physics.reflector.study --write "$out"
python -m experiments.physics.reflector.study --write "$out" --cache "$COMPAT_CACHE"
python -m experiments.physics.reflector.gap --write "$out"
python -m experiments.physics.reflector.gap --write "$out" --refine
python -m experiments.physics.reflector.gap --write "$out" --focus
```

The small check includes reversing all sheet normals. In [model.py](model.py),
`assemble(plate=0)` omits the plate. `fields(m, points_m)` returns E and H
matrices with consecutive xyz rows per observation, in V/m and A/m per ampere.
