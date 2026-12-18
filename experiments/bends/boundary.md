# Where does the perfect-conductor condition fail?

**Probe the field on more intervals than the solver used to fit the current.** At the 10 mm elbow, one check gave 0.000206 V/m. A finer check of the same current gave 0.787 V/m. Both are lower bounds on the spatial RMS of the tangential electric field that the perfect conductor should cancel. The coarser test hid structure along the wire.

The following comparisons use the finest test space, with both directions tangent to the tube. The [physical shapes and drives](protocol.md) stay fixed as the surface solve refines. The uniform axial model has $m=0$. Each subsequent column adds an angular harmonic of the current, and the mixed solves allow current around the circumference.

| Patch and axial solve level | $m=0$ | $m=1$ | $m=2$ | $m=3$ |
| --- | ---: | ---: | ---: | ---: |
| Compact 10 mm elbow, level 2 | 14.317 | 0.822 | 0.787 | 0.787 |
| Same, level 4 | 14.317 | 0.486 | 0.424 | 0.424 |
| Compact 2 mm elbow, level 4 | 43.091 | 4.310 | 0.830 | 0.678 |
| Doublet upper elbow, level 2 | 2.782 | 0.102 | 0.0927 | 0.0927 |
| Doublet lower elbow, level 2 | 25.509 | 3.391 | 3.338 | 3.338 |
| Doublet drive, level 2 | 5.128 | 1.566 | 1.547 | 1.547 |

All entries are in V/m. At the lower elbow, going from $m=0$ to 1 reduces the circumferential component of the projection from 24.90 to 0.579 V/m. Its axial component remains 3.34 V/m. More angular modes have little effect there. On the compact **2 mm** radius bend, a second harmonic makes a substantial difference.

## Which cuts help?

At $m=1$ start with the level 2 doublet. Quadruple the panel count in the named sections, preserving the shape and the 40 mm drive. Each row uses the same test space.

| Refined sections | Total panels | Upper elbow (V/m) | Lower elbow (V/m) | Drive (V/m) | Impedance change (mΩ) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 196 | 0.102 | 3.391 | 1.566 | — |
| Both upper elbows | 232 | 0.052 | 3.391 | 1.566 | 0.007 |
| Both lower elbows | 232 | 0.102 | 3.435 | 1.722 | 0.086 |
| Straight drive | 220 | 0.102 | 1.822 | 1.120 | 0.320 |
| Both lower elbows and drive | 256 | 0.102 | 1.781 | 0.771 | 0.353 |

**The largest detected error need not identify the best place to add cuts.** The lower elbow responded clearly to refining the neighboring drive. Refining the lower elbows alone gave no clear benefit there. Refining the upper bends did help locally. The largest impedance movement was about 0.00035 Ω on a roughly 1 kΩ port. A future mesh study should try adjacent sections as well as the patch with the largest defect, then retest on common boundaries.

The ordering depends on test resolution. On test level 16 the lower elbow appeared to improve from 2.37 to 0.95 V/m when only those elbows were refined. Levels 64 and 128 gave 3.35 and 3.39 V/m before the change, 3.29 and 3.44 V/m after. The apparent worsening is smaller than the final test increment. Across all cases, the largest increase from test level 64 to 128 was 8.26%. Repeating the level 2 baseline and lower-elbow controls at quadrature order 12 changed common combined projections through test level 32 by less than 0.000001 V/m. The richer tests are follow-ups prompted by the coarse results.

## What is being measured?

On the prescribed perfectly conducting sheet, the total tangential electric field, including the impressed drive, should vanish. For a patch of area $S$ use the area RMS of its complex peak phasors,

$$
F^2=\frac{1}{S}\int_S\left(|E_t|^2+|E_\phi|^2\right)\,dS.
$$

For any finite family of test fields $g_i$ supported there, let $b_i=\int_S g_i^*\cdot E\,dS$ and $M_{ij}=\int_S g_i^*\cdot g_j\,dS$. Orthogonal projection gives $b^* M^{-1} b/S \le F^2$. We report the square root of the left side in V/m. The inequality holds for exact integration. The computed values carry quadrature error. A large projection identifies a boundary violation. A small one can miss finer structure or cancellation within each test.

On a section of centerline length $L$, use $dS=a h\,ds\,d\phi$ with $h=1-a(\kappa_1\cos\phi+\kappa_2\sin\phi)$ in the transported frame. All integrals can divide out $2\pi a$, giving $L$ in place of $S$. For each real harmonic $f$ through order four, including the constant, test with

* an axial unit tangent times $u(s)f(\phi)$ for each continuous linear hat $u$ vanishing at the patch ends,
* a circumferential unit tangent times $v(s)f(\phi)/h$ for each constant panel pulse $v$.

The angular parts of the mass matrices are the averages of $h f_i f_j$ and $f_i f_j/h$, evaluated at 64 evenly spaced angles. At the smallest bend radius $h\ge 1/2$. The axial parts are the ordinary hat and pulse mass matrices. The two components are orthogonal. This physical normalization lets us combine the projections as a root sum of squares.

[boundary.py](boundary.py) reconstructs the sheet current and its divergence from endpoint, hoop and quadratic coefficients. It reuses the [surface interaction integrals](integrals.cpp) on a finer mesh. Each child receives the same physical polynomial, including its quadratic coefficient scaled by the squared length fraction. The drive and geometry stay fixed. Rectangular integration allows different axial cuts on the test and source sides, even inside one smooth arc. Integration by parts on the scalar potential requires the pair of adjacent contributions to each interior hat. The pulse test runs around the tube without crossing a panel boundary.

## What happens right at the drive?

At the lower elbow's junction with the straight drive, the coefficient of the logarithmic electric field term was **6.10 V/m**. It rose to **14.33** after refining only the lower elbows, fell to **1.57** with only the drive refined, and was **5.93** with both. These [ring RMS coefficients](evidence/boundary_jumps.csv) use $m=1$. Repeating all ring checks at order 12 changed each coefficient by less than 0.00001 V/m. The last case has the smallest projected defect across the drive. A single seam captures only part of the field.

To calculate this, take the right limit minus the left limit of the physical current divergence $D=(\partial_s I+\partial_\phi H)/(2\pi a h)$ at the junction. Use the metric on each side separately. In local physical coordinates $x$ along the tube and $y$ across it, the singular part of the axial field is

$$
-\frac{j\eta}{2\pi k}\Delta D\,\log(a/|x|).
$$

Differentiating the potential of the jump leaves a line integral of $1/(4\pi\sqrt{x^2+y^2})$ along the seam. The same logarithm appears in the [arm power check](transition.md#why-a-sharp-change-is-possible-on-straight-wire). A bounded step in the impressed field adds no logarithm. The test compares this coefficient with an independent static field integral on a straight cylinder.

## Interpreting the evidence

[boundary.csv](evidence/boundary.csv) labels the solve by axial `level`, additional `local` splits and angular order `m`. `test_level` multiplies the first level's test panel count over each marked patch. On an elbow and the drive, 1 gives 3 and 4 panels respectively. At 128 the test uses **384 elbow panels and 512 drive panels**. Fixed-level angular tests can be almost blind to axial errors. For example the 10 mm compact elbow at solve level 2 and $m=3$ gives **0.000206 V/m** on test level 1 and **0.787 V/m** on test level 128 for the same current.

Surface charge can jump at a panel junction. Locally the angular integral of $1/\sqrt{z^2+a^2\delta^2}$ over $0<\delta<b$ is $\operatorname{asinh}(ab/|z|)/a$. A jump therefore leaves a logarithm in the axial derivative of the potential. To resolve the steep field there, start with test level 8, which includes every possible solution cut on these patches. For finer tests, divide each of those intervals into $n=2,4,8,16$ pieces. Place each cut $u=i/n$ at fraction $4u^3$ for $u\le1/2$ and $1-4(1-u)^3$ otherwise. The spaces are nested so the bound can only increase when the **tests** refine at fixed current. Refining the **solve** can move it either way.

The extra straight controls use only the first test level. On the bend they span $z=-100$ to $-60$ mm and $x=60$ to $100$ mm. On the negative-$y$ side of the doublet they cover the outer 9.3 m of arm and the central 12.6 m of vertical. The elbow readings also use this side. The drive spans the straight driven interval in each [fixture](geometry.py).

[Tests](test_boundary.py) check the projection against two known fields on a curved patch, recover signed voltages from the independent [ring probe](loop.md), verify Galerkin cancellation and confirm that refining the test space alone cannot reduce the measured projection. The field calculation shares the solve's Green function. This is an internal consistency check on an idealized sheet. It cannot validate a physical source model or convert a field residual into impedance error.

Run from the checkout root using NumPy, SciPy and a C++17 compiler with OpenMP.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sci=.venv-scipy/bin/python
"$sci" -m unittest experiments.bends.test_boundary
"$sci" -m experiments.bends.boundary > /tmp/boundary.csv
"$sci" -m experiments.bends.boundary --jumps > /tmp/boundary_jumps.csv
```
