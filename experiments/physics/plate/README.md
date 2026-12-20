# How much of the detuning comes from the reflector?

A metal plate changes the current in a nearby dipole. It also contributes its
own field at the dielectric. **Keeping only the first effect gives a
97% error in the reflector's contribution to the material slope** in this
[fixture](../../../research/physics/first-experiment.md). This gives the
[joint calculation](../joint/comparison.csv) a way to detect missing
plate–dielectric interactions before considering strong dielectrics.

## What the empty cube predicts

We solved the dipole and reflector in air at 299.792458 MHz. The empty cube
measures 80 mm on a side. The input impedance is $Z$, the first change
per unit increase of relative permittivity at $\epsilon_r=1$ is $S$, and
$T_x,T_z$ measure how that slope changes when the cube moves along each
positive axis. Moving it toward the dipole is positive $x$.

| Quantity | Dipole alone | With reflector | Reflector contribution |
| --- | ---: | ---: | ---: |
| $Z$ (Ω) | 84.856 + j49.077 | 39.728 + j91.752 | −45.128 + j42.674 |
| $S$ (Ω) | 0.6512 + j2.6607 | 1.1839 + j4.9068 | 0.5326 + j2.2461 |
| $T_x$ (Ω/m) | 14.877 + j109.420 | 12.255 + j122.565 | −2.622 + j13.145 |
| $T_z$ (Ω/m) | 14.411 + j25.852 | 12.828 + j40.942 | −1.583 + j15.090 |

For the negative control, we retained all induced metal currents in the
solve and removed the plate field from both factors of the reciprocity
integral. The predicted change in $S$ due to the plate became
$-0.1085 + j0.1087$ Ω. The complex errors in the three differences were
96.67%, 62.75% and 71.11%. This test probes the interaction in both
directions. Repeated scattering within the body first enters at higher
orders in contrast.

## How to reproduce the prediction

[model.py](model.py) uses the [triangle EFIE](../../bends/rwg.py) for both
pieces of metal, with [Rao–Wilton–Glisson functions](https://doi.org/10.1109/TAP.1982.1142818)
normalized to 1 A across each interior edge. See the [disk comparison](../disk/convergence.csv)
for a separate test of open conducting sheets. The reference uses 52 axial
intervals on a 12-sided tube of circumradius 1 mm, with 16 × 16 cells on
the plate graded toward its edges. Each cell splits into two triangles.
The fixed 1 V peak drive covers the central $0.5/21$ m of continuous metal.
For real drive vector $v$ and solved edge currents $i$, the feed current
is $I=v^T i$, the axial current averaged over the drive.

```python
from experiments.physics.plate.model import assemble, fields
from experiments.physics.plate.study import ANCHOR, CENTER

m = assemble(**ANCHOR)             # m.bare() removes the reflector
i = m.solve()
E, H = fields(m, [CENTER], order=7)
e = E @ i / (m.v @ i)             # three complex V/m per feed ampere
```

For $G=e^{-jk|x-y|}/(4\pi|x-y|)$ and each edge current $f$, the
[off-surface integrator](fields.cpp) evaluates

$$
E_f=-\frac{j\eta}{k}\int (k^2Gf+\nabla_x G\,\nabla_s\cdot f)\,dA_y,
\qquad H_f=\int \nabla_xG\times f\,dA_y.
$$

The columns are per edge ampere, with consecutive $x,y,z$ rows for each
point in metres. The method uses ordinary Gauss integration at positive
clearance. It has no singular or on-surface limit treatment.

With $e$ the total field per feed ampere, the [reciprocity formula of Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2)
gives $S=-j(k/\eta)\int_D e\cdot e\,dV$ with **no conjugation**. To
obtain $T_x$ or $T_z$, replace the volume integral by the integral on
the positive face minus the one on the negative face. The metal solution
stays fixed. The constants follow the wire reference, with wave speed
299.8 Mm/s and impedance 376.73 Ω.

## Checks and limits

* [Independent refinements](spread.csv) changed the plate contribution by
  **0.163% for $S$, 0.306% for $T_x$ and 0.312% for $T_z$**, summing the
  magnitudes of changes one at a time. These include 78 axial intervals,
  16 sides, 20 × 20 plate cells, reversed plate diagonals and increased
  assembly, field and cube quadrature orders. The $x$ total includes the
  last [centered difference](displacements.csv). Its error relative to
  face integration fell from 0.00519 to 0.00130 to 0.000323 Ω/m for
  steps of 1, 0.5 and 0.25 mm. The $z$ prediction uses the same face rule.
* **Tube shape matters more than higher angular modes here.** On either
  the 8- or 12-sided tube, retaining mean and first sine and cosine
  harmonics of the signed edge flows changed all three differences by
  less than 0.00001%. With those harmonics fixed, going from 8 to 12
  sides moved the differences by 0.145%, 0.425% and 0.488%. This reduced
  space still allows circumferential current.
* The spread measures the last steps of refinement. Residual bias can be
  larger. A straight line through the 12- and 16-sided values versus
  $1/n_{\rm sides}^2$ extrapolates to changes of 0.122%, 0.349% and 0.409% from
  the 12-sided reference at fixed axial and plate resolution. This is a
  diagnostic only. For the bare dipole, the slopes differ from the
  [1,024-mode circular tube](../cube/bare.csv) by 0.082%, 0.088% and
  0.260%. A tighter reference should use a circular surface directly.
* Accepted and radiated powers agree to within $10^{-13}$ relative across
  the physical solves. They share the smooth triangle quadrature. The
  [focused tests](test_model.py) also change the radiation rule, integrate
  the feed current through horizontal cuts, and check $E,H$ with elementary
  dipoles. On a smaller 484-edge mesh, the net real Poynting flux through
  the empty cube was 1.30 pW. The imaginary flux agreed with
  $k\int_D (|E|^2/\eta-\eta|H|^2)\,dV/2$ to 0.0012% relative.

[metal.csv](metal.csv) gives the complex values for each mesh and control.
The table above uses `case=anchor` and `mode=bare` or `plate`. The `omit` rows
are the negative control. The `edge8` and `assembly` cases include
`angular0` and `angular1` for the fixed-polygon comparisons.
The column `n` counts all interior edges in the assembled system before restriction.

From the repository root with NumPy, SciPy and a C++17 compiler supporting
OpenMP, run the focused tests, summarize the stored data or regenerate
the three tables in a separate directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.plate.test_model
python -m experiments.physics.plate.study --read experiments/physics/plate
python -m experiments.physics.plate.study .build/plate
```
