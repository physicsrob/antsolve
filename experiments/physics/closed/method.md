# Interior resonance controls

[Results and commands](README.md) · [Main study](study.py) ·
[Other mode and derivatives](controls.py)

## Reference

[NEC-2 example 9](https://q82.uk/projects/cebik/modelling/86.%20NEC-2%20Manual%20Sample%20Files.pdf#page=6)
warns about the spherical cavity near $x=ka=2.744$ in its magnetic
patch calculation. Here the unknown is the electric current on a
closed perfectly conducting surface. A magnetic field test and an
electric field test can fail in different ways at the same frequency.

With $e^{j\omega t}$ convention and the incident wave
$\hat x e^{-jkz}$ V/m, use $\psi_n(x)=xj_n(x)$ and
$\xi_n(x)=x[j_n(x)-jy_n(x)]$. Write $A_n=\psi'_n/\xi'_n$ and
$B_n=\psi_n/\xi_n$, so scattering zeros follow
[Sepehripour et al., Eq. 7](https://pure.tue.nl/ws/portalfiles/portal/305657948/Multi-Mode_Analysis_of_Scattering_by_Bodies_of_Revolutions_via_the_Combined-Field_Integral_Equation.pdf#page=6)
with the signs absorbed into the field factors below. For $w_n=2n+1$,

$$
Q=\frac{2}{x^2}\sum_n w_n (|A_n|^2+|B_n|^2), \qquad
F_+=\frac{-j}{2x}\sum_n w_n(A_n+B_n),\qquad
F_-=\frac{-j}{2x}\sum_n w_n(-1)^{n+1}(A_n-B_n).
$$

Here $Q$ is scattering cross section divided by $\pi a^2$. The
forward and backward fields are complex Cartesian $x$ components,
normalized by $a E_{\rm inc,x}(0)e^{-jkr}/r$. Report
$|F_{\rm calc}/F_{\rm exact}-1|$ and the same ratio for derivatives.
The [reference](sphere.py) sums orders 1 through 18. [Tests](test_closed.py)
check 28 terms near the first mode, the optical theorem
$Q=-4\operatorname{Im} F_+/x$ and the small-sphere limit $10x^4/3$.

## Locating a mode

Subdivide an icosahedron into $20n^2$ facets using the
[dielectric study's mesh](../boundary/body.py). Project vertices onto
the unit sphere and scale all coordinates to recover volume $4\pi/3$.
The inscribed control skips the final scaling. Use $\eta=376.73$ Ω.
Assemble $A i=v$ by the [electric sheet method](../../../research/physics/conducting-surfaces.md#proposed-surface-equation)
with real edge functions and [analytic source subtractions](../../bends/rwg.cpp).
Each unknown is edge flux in amperes, and $v$ tests the incident field.
For this scattering problem the equivalent electric current must
cancel the incident wave inside.

Define $C i$ to be the **negative** scattered electric field at the center.
Its three rows come from reciprocal unit dipoles. The analogous $C_H$
maps to negative $\eta H$ at the center. Both maps are checked against
direct field integration for arbitrary complex currents.
For the first TM dipole mode take $c$ to be the $x$ row of $C$.
For the first TE dipole mode take the $y$ row of $C_H$. Starting near
$\psi'_1(x)=0$ or $\psi_1(x)=0$, respectively, find a zero of the
imaginary part of

$$
s(x)=\frac{\eta}{c A^{-1} c^\dagger}.
$$

The row is chosen to detect the expected mode even if the plane wave
couples weakly to it. This scalar has units of square metres. Its
linearized width in $ka$ is $\operatorname{Re}s/\partial_x\operatorname{Im}s$,
using a secant slope. For an isolated simple mode with slowly varying
excitation this estimates the half-width at half maximum of squared
amplitude. The [offset samples](sphere.csv) test that approximation.
The located point is a diagnostic frequency, with no claim of finding
the precise maximum of each observable.

The first TM and TE roots on the exact sphere are approximately
2.74370727 and 4.49340946. There is no singularity in their physical
scattered fields. The respective coefficients $A_1$ and $B_1$ vanish.

## Interior controls

For the electric center penalty solve

$$
(A+\lambda a^2 C^\dagger C/\eta)i
 =v+\lambda a^2 C^\dagger E_{\rm inc}(0)/\eta .
$$

The Hermitian product penalizes residual interior field. This adds
three positive semidefinite terms and changes the discrete equation.
The original EFIE residual is tabulated separately as `efie_resid`.
The construction is inspired by [van den Berg, Korkmaz and Abubakar](https://repository.tudelft.nl/file/File_1eecf58d-4f53-4141-84c1-f83402c3ca35#page=1),
who use an interior **surface** and a magnetic field equation. Here
only one point and a rank-three update are used, with $\lambda=1$
unless noted. At the 180-triangle TM peak, varying $\lambda$ from
0.1 to 10 changes backscatter error from 1.8951% to 1.8954% and
center electric residual from 0.0097 to 0.000097 V/m. A tighter penalty
can improve that residual without improving exterior accuracy.
In [second.csv](second.csv) the `center_H` control substitutes
$C_H$ and $\eta H_{\rm inc}(0)$.

## Combined equation

Let $f_m$ be one signed edge function, $\mathbf n$ the outward normal
and $KJ$ the principal-value curl of the outgoing single layer.
The interior limit is $H_{\rm scat}^-=KJ+\mathbf n\times J/2$.
Form the conventional magnetic system $M i=u$ by testing

$$
\eta\left(\tfrac12 J-\mathbf n\times KJ\right)
  =\eta \mathbf n\times H_{\rm inc}
$$

against the same real $f_m$. [magnetic.cpp](magnetic.cpp) integrates
the curl for each ordered triangle pair using
$\nabla G\times(y-b)=\nabla G\times(x-b)$ with source position $y$,
test position $x$ and opposite vertex $b$. The [source integrals](../boundary/kernel.cpp)
are shared with the dielectric experiment. The self principal value
vanishes on a flat face. [magnetic.py](magnetic.py) supplies half
the mass matrix separately. A [trace check](trace.py) approaches the
surface 0.1 µm from inside with a random edge current and integrates
$-\eta\mathbf n\times H_{\rm scat}^-$ directly. The relative vector
difference is below $10^{-3}$ on 80 triangles.

Solve $(A+\beta M)i=v+\beta u$ with $\beta=1$ or 0.01.
This simple combination tests sensitivity to the magnetic weight.
It lacks the mixed spaces and regularization of
[Merlini et al.](https://arxiv.org/abs/1903.08217).
All implementations here have limited scope. Neither the penalty nor
the magnetic test applies to a free sheet with no interior.

## Diagnostics

* Estimate the matrix 1-norm condition number from the LU factors
  with LAPACK `zgecon`. Report the norm of the residual divided by the
  right-hand-side norm separately for the solved and original systems.
* Integrate $Q_{\rm sca}$ from both far-field polarizations using
  12 Gauss nodes in direction cosine and 24 equally spaced azimuths.
  Compute $Q_{\rm ext}=\eta\operatorname{Re}(i^\dagger v)/\pi$ for
  these unit radius and incident amplitude values. Report
  $|Q_{\rm ext}/Q_{\rm sca}-1|$. The two estimates share solved currents.
* [Direct dyadic fields](../boundary/body.py) at the center and six
  interior points are cross-checked at the located frequencies using
  vector and scalar potentials. The `potential_check` column divides
  the combined electric field difference norm by the larger of the
  scattered field norm and 1 V/m.
* The base rule uses degree-six smooth quadrature, near-pair cutoff
  1.65 times the sum of facet radii and outer order 10 per coordinate.
  The `quadrature` control raises the cutoff and order to 2.2 and 14,
  and the angular integration to 14 by 28. The shift between meshes
  greatly exceeds this change. An isolated sphere and one direction
  of incidence give no general error bound.
