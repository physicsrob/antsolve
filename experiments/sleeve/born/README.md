# How much does a little dielectric change a routed doublet?

Use the [7.1 MHz doublet](../../../examples/feeder_clearance.py) in free space
without a support, wall or soil. A 1 V peak drive acts on 40 mm of continuous
metal. Integrate the **bare** electric field from the PEC radius of 1 mm to
1.5 mm all along the path, including bends and drive, flush with both open
rims. This checks the first change at air independently of the jacket
equations. It shares the metal solve with them.

With peak phasors and positive time convention, let $I$ be the feed current,
$k$ the free-space wavenumber, $\eta$ the wave impedance and
$\epsilon_r=1+u-j\tau$. At $u=\tau=0$ the two slopes are

$$
Z_u=-\frac{jk}{\eta I^2}\int E\cdot E\,dV,\qquad
P_\tau=\frac{k}{2\eta}\int |E|^2\,dV.
$$

The [reciprocity identity](../../lab/loops/README.md#transparent-box) for
admittance gives the first result through $Z=1/Y$. Conjugating the field
there would lose its phase. The second result follows from dielectric loss.
It measures only the prospective jacket heat.

## Numerical controls

[Sample the field](measure.py) on each half-panel using Gauss nodes $x$
on $[0,1]$ at panel fractions $x^2/2$ and $1-x^2/2$. Use Gauss nodes in
log radius and equally spaced angles. The volume measure at radial direction
$n$ is $r(1-r\,\boldsymbol\kappa\cdot n)\,dr\,d\phi\,ds$, where
$\boldsymbol\kappa$ is the curvature vector. A [geometry check](test_measure.py)
integrates the outward centroid shift on each bend. Rotate the first half
about the vertical by 180° to obtain the second, checking the reversed
field at one pair of points on every panel pair.

| Grid | Panels | Angular order | Assembly order | Half-panel × radial × angles | $Z_u$ (Ω) | $P_\tau$ (µW) |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 98 | 1 | 8 | 4 × 3 × 6 | −259.56355 + j458.00377 | 268.25955 |
| Axial | 196 | 1 | 10 | 4 × 3 × 6 | −259.41206 + j457.81701 | 268.27383 |
| Angular | 196 | 2 | 10 | 4 × 3 × 6 | −259.41211 + j457.81706 | 268.27382 |
| Quadrature | 196 | 1 | 10 | 6 × 4 × 8 | −259.41215 + j457.81719 | 268.27394 |

The last two rows each change one aspect of the axial case. The denser
integration moves both slopes by about 0.4 parts per million. The combined
panel and assembly change moves $Z_u$ by 0.046% and $P_\tau$ by 0.005%.
This says less about individual components. For example, the axial field
on the arms contributes 36.7 nW on the coarse mesh and 21.6 nW on the
finer mesh. Neither comparison bounds the error near a rim.

## What a radial estimate misses

Compare the quadrature row with the field of a locally uniform line charge,
$E_r=j\eta I'(s)/(2\pi k r)$, using the same net axial current. Integrate
its squared slope exactly on each panel and use $\log(b/a)$ for the radial
integral. This diagnostic omits axial and hoop fields and angular variations
in radial field. Its bias below is relative to the full field in that region.

| Both halves | $Z_u$ (Ω) | $P_\tau$ (µW) | Axial share of $P_\tau$ | Line bias in $P_\tau$ |
|---|---:|---:|---:|---:|
| Arms | −108.80950 + j187.14315 | 109.13043 | 0.020% | +0.302% |
| Top turns | −0.00924 − j0.01503 | 0.00884 | 0.003% | −2.729% |
| Legs | −150.12246 + j270.16473 | 158.78157 | <0.001% | −0.089% |
| Bottom turns | −0.25558 + j0.28461 | 0.19164 | 0.051% | −0.940% |
| Drive | −0.21538 + j0.23973 | 0.16146 | 10.162% | −9.755% |

The line estimate overpredicts total heating slope by just **0.064%**.
The drive contributes only 0.060% of the total, and errors on the two long
regions partly cancel. A small total discrepancy can hide a local one.

## Does the jacket solver recover the slopes?

With solver revision `188fd5e`, [differentiate](transparent.py) at exactly
$\epsilon_r=1$ in direction $-j$ using forward mode. Multiply the
impedance tangent by $j$ to recover $Z_u$. Both solves recover the bare
impedance and give zero jacket heat.
Compare each to its own bare mesh, using denser quadrature on 196 panels.

| Panels | Jacket $Z_u$ (Ω) | Relative complex error | Jacket $P_\tau$ (µW) | Relative bias |
|---|---:|---:|---:|---:|
| 98 | −259.55624 + j457.98938 | 0.003066% | 268.25143 | −0.003026% |
| 196 | −259.41039 + j457.81388 | 0.000712% | 268.27204 | −0.000706% |

The earlier static charge model (`d75fda2`, data in `7d6a877`) gave
0.009095% and −0.008947% on 196 panels. The new solver projects jacket
current moments onto the radiating surface, treats the two annular end
faces and adjusts the local vector potential. Together these changes
bring both slopes within 8 parts per million of the field integral on
this mesh. The change in the field integral under panel refinement is
larger.

The agreement tests the **total first variation**. It gives no bound on
regional jacket errors, a finite contrast such as $2.3-j0.01$, or a wall
interaction. See also the [straight finite-contrast checks](../axial/README.md)
and the [paired wall and soil calculation](../siteborn/README.md).

## Reproduce

The first command replays [fields.csv](fields.csv) and [jacket.csv](jacket.csv)
with the standard library. The rest regenerate the study using PyTorch,
NumPy and C++17. The volume sampling takes several minutes on one core.

~~~sh
python -S -m experiments.sleeve.born.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.born.test_measure
out=.build/born
python -m experiments.sleeve.born.measure coarse axial angular quadrature --output "$out/fields.csv"
python -m experiments.sleeve.born.transparent coarse axial --output "$out/jacket.csv"
python -S -m experiments.sleeve.born.check --folder "$out"
~~~
