# Apparent heating in a lossless block

**Integrating the inward Poynting flux and subtracting scattering from
extinction can give the same spurious heating.** For real permittivity
there is a third check. Calculate the radiation of the equivalent
currents used to reconstruct the interior. Ideally their field outside
the solid vanishes.

## One sheet and a block

Prescribe a peak current of $1+2j$ A across the shared diagonal of two
triangles forming a 1 m square sheet. Its center is $(0.5,0.5,-1.8)$ m.
The 0.7 m cube is centered at $(0.5,0.5,0)$ m, with faces parallel to
the coordinate planes. Use $k=1$ rad/m in air. Holding the sheet current
fixed isolates the dielectric response from the feed and metal solve.

Measure the inward power through an imaginary cube of half-width 0.9 m
centered on the solid. Use **both** the prescribed and induced fields in
$\tfrac12\operatorname{Re}(E\times H^*)$. The [table](leakage.csv) also
records the result after omitting the prescribed field from this integral.

## Two ways to see the error

In the [coupled equations](../../../research/physics/joint.md#one-electromagnetic-problem),
let $u=(J,M/\eta_0)$ collect the equivalent electric and scaled magnetic
currents. With $b$ the tested incident electric and scaled magnetic fields,
the solid solves $(D_0 + D_1)u=b$. Here $D_0$ uses air and $D_1$ uses the
interior material.

The [power calculation](../../../antsolve/solvers/joint/power.py) subtracts
scattered radiation in air from the work done by the incident field.
For **lossless** media the work on either side can also be integrated
over a far sphere in the corresponding unbounded medium. Up to integration
and solve errors,

$$
P_{\rm apparent}=\tfrac12\operatorname{Re}(u^H b)-P_{\rm sca}
=\tfrac12\operatorname{Re}(u^H D_1 u).
$$

Set $s=\sqrt{\epsilon_r}$ for real positive relative permittivity. To
measure the last term, evaluate radiation at wave number $s k$ and
impedance $\eta_0/s$. The [field routine](../../../antsolve/solvers/joint/fields.py)
uses $\eta_0$, so multiply its magnetic coefficient by $s$ and divide
the integrated power by $s$. Reversing the signs of both currents has no
effect on power. The resulting leakage should fall with mesh refinement.

## What changed under refinement

At relative permittivity 2 the true absorption is zero. Every power
below is in nW. The last two columns use different numbers of Gauss
points per axis on each face of the integration box. The mutual order
controls a separate integral between the sheet and the solid.

| Triangles | Mutual order | Apparent heat | Leakage | Flux, 14 | Flux, 18 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 6 | 3408.425 | 3408.432 | 3402.024 | 3401.630 |
| 48 | 6 | 24.922 | 24.922 | 16.051 | 15.511 |
| 108 | 6 | 10.887 | 10.887 | 2.951 | 2.928 |
| 108 | 8 | 10.885 | 10.885 | 10.914 | 10.891 |
| 108 | 10 | 10.885 | 10.885 | 10.907 | 10.884 |

The 108-triangle model at mutual order 6 shows why the two integrations
need independent checks. Refining the box rule changes its reading by
0.023 nW, yet the work and flux estimates differ by almost 8 nW. Raising
the mutual order to 10 reduces that difference below 0.001 nW. The
remaining 10.885 nW of apparent absorption matches the leakage.

For the lossy control, use $\epsilon_r=2-j0.2$. At mutual order 6 the
three meshes yield 13.449, 13.482 and 13.581 mW. On each mesh the
work and 18-point flux agree within 10 nW. Refining from 48 to 108
triangles moves the inferred heat by about **100 µW**. Both checks
use the same approximate currents, so agreement can coexist with a
much larger change in the solution. Omitting the sheet field on the
coarsest mesh gives −1.131 mW of inward flux, the negative of the
scattered power.

Use the lossless test to detect poor resolution. The fictitious-medium
calculation above requires real permittivity. It supplies no correction
or error bound for a lossy dielectric. Keep the signed residual visible
and compare the loss with an independent volume calculation.

## Reproduce

Use Python, NumPy, PyTorch and a C++17 compiler. From a source checkout
run the [calculation](study.py) and [focused tests](../../../tests/joint/test_power.py).

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.joint.power.study
python -m unittest tests.joint.test_power
~~~
