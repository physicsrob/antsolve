# The remaining error near resonance

Use the [wide dipole](../axial/) at $L/\lambda=0.422578$ with
$\epsilon_r=2.3-j0.01$. The projected model on 184 panels gives
$X=-47.70$ mΩ and the Maxwell calculation gives $-49.40$ mΩ.
Each shift subtracts the matching bare impedance. The resulting shift
error is $-1.329+j1.701$ mΩ.

At fixed currents the projected reaction exceeds the exact one by
**6.377 mΩ in reactance**. Replacing the actual axial polarization by
a uniform profile in one local coupling accounts for 5.799 mΩ of that.
Letting the interior polarization respond cancels 4.745 mΩ.
The following [contributions](results.csv) use the same metal and
polarization currents in every term.

| Projected minus volume reaction | R (mΩ) | X (mΩ) |
|---|---:|---:|
| Metal with axial polarization, assumed profile | +0.8093 | +5.7986 |
| Metal with axial polarization, remaining kernel error | +0.0285 | +0.0900 |
| Axial polarization with itself | +0.0300 | +0.0849 |
| Radial polarization, interpolation between wall values | +0.0170 | +0.0630 |
| Radial polarization, infinite-cylinder kernel | +0.0317 | +0.1197 |
| Outgoing sine term, including charges | −1.6812 | +0.2204 |
| **Total at fixed currents** | **−0.7647** | **+6.3767** |

## Where the other 4.7 mΩ went

The metal's axial vector potential falls across the insulation roughly
as the logarithm of radius. Two axial polarization currents with the
same total can therefore have different coupling to the wire. The
six extra profiles can redistribute that current through the wall
without changing its integral or the surface charges.

In the [controlled re-solve](relax.csv) the corrected profile contributes
$+0.80931+j5.79860$ mΩ to **routed minus modified** at fixed currents.
Letting the six interior profiles respond adds $-0.60446-j4.74468$ mΩ.
Readjusting all remaining currents adds less than 0.0001 mΩ.
Consequently the **change when applying the modification** has the
opposite sign to that sum, $-0.20484-j1.05383$ mΩ. It moves reactance
closer to Maxwell, to $-48.754$ mΩ, and moves resistance farther away.

For the budget below keep the **routed minus Maxwell** sign. Compare the
observed shift error $E$ with the fixed-current sum $D$ above. The
difference $E-D$ still includes errors in representing the currents.
Use a separate control $S$ for numerical and basis effects. Keep both
annular ends, the same six profiles and the same metal mesh. Replace
only the jacket response by its [static limit](../static.py). Subtract
the [meridian static shift](../dynamic/), computed as the reference
Maxwell shift plus the static-minus-Maxwell difference on a common
field grid. This comparison takes out the large physical effect of
freezing the jacket.

| Contribution (mΩ) | 184 panels | 296 panels |
|---|---:|---:|
| Observed $E$ | −1.32910 + j1.70110 | −1.35797 + j1.48964 |
| Fixed currents $D$ | −0.76467 + j6.37665 | −0.76536 + j6.37727 |
| Difference $E-D$ | −0.56444 − j4.67555 | −0.59261 − j4.88763 |
| Static control $S$ | +0.03980 + j0.06581 | +0.01130 − j0.14524 |
| Interior profiles $H$ | −0.60446 − j4.74468 | −0.60446 − j4.74469 |
| Remaining currents $T$ | −0.00002 − j0.00008 | −0.00002 − j0.00008 |
| **Unexplained $E-D-S-H-T$** | **+0.00024 + j0.00341** | **+0.00056 + j0.00238** |

The first contribution to $D$ already includes the profile change at
the original currents. Only $H+T$ is added here.
The small remainder is a consistency check. The static control is an
estimate of discretization effects, and the re-solve changes one
coupling. Other changes to the currents can cancel. Neither the residual
nor the difference between meshes bounds the error for another tube,
a bend or a set of coupled antennas.

## Hold both currents fixed

[Normalize](current.py) the routed solution to 1 A of physical
terminal current. Let $J$ denote the free metal current, $(R,U)$ the
radial and axial polarization currents in the volume, and $W$ the
projection of polarization current onto the metal. The
[material extension](../extension.py) recovers all six additional radial
profiles, including their interior fluxes. The drive acts on $J$.

For a reciprocal reaction matrix $A$, the unconjugated form $x^TAx$
at the driven solution with unit terminal current equals the impedance.
Replacing the approximate operator with the exact one **at that same
current** isolates the direct error. For exact solution $x_*$,
$x^TAx-x_*^TAx_*=(x-x_*)^TA(x-x_*)$ because the drive tests their
difference to zero. Thus there is also a quadratic error in the fields.
Numerical integration and reference discretization can contribute to
the measured remainder.

Use $C(u,v)$ for the vector reaction with $\cos(k\rho)/(4\pi\rho)$ at
separation $\rho$. The scalar cosine part already uses the full bound
charges on both cylinders and both end faces. The material term also
cancels. The remaining cosine terms in projected minus exact impedance
are $j\eta k$ times

$$
\begin{aligned}
&2C(J,W)-2C(J,U)-2J^T\Lambda W \\
&+ C(W,W)-C(U,U) \\
&+ L_r(R_{\rm two})-C(R,R).
\end{aligned}
$$

Here $\Lambda$ is the [local logarithmic drop](../../../antsolve/solvers/joint/_jacket.py)
for a uniform axial current density over the wall. To test that profile
assumption, replace $2J^T\Lambda W$ by the integral of
$2J(z)U(r,z)\log(r/a)/(2\pi)$ over volume. This intermediate also removes
the use of projected endpoint hats in the local term.
The infinite-cylinder form $L_r$ acts on $2\pi rR$ at common $z$ with
kernel $\min(r,s)/(4\pi\max(r,s))$. Compare the interpolation
$R_{\rm two}$ from the inner and outer fluxes against all profiles in
this same kernel, then compare the full profile integral with the
finite radiating cylinder.

## Independent vector potential

[Solve](helmholtz.py) in vacuum for the two components of the vector
potential. For each component source $S$, the meridian equation for
$2\pi$ times its Green potential is

$$
[-\partial_r(r\partial_r)-r\partial_z^2+m^2/r-k^2r]\,v=2\pi rS .
$$

Axial current uses $m=0$ and even reflection about $z=0$. Radial current
uses $m=1$ and odd reflection, with zero potential on the axis.
Use continuous tensor elements with boundaries at every source panel
and both cylinders. Integrate with ten Gauss points per coordinate.
Recover the cosine kernel by solving separately for real and imaginary
source parts and taking the real Green response before recombination.

For the outgoing sine part include both vector and scalar charges
by using transverse plane-wave amplitudes. For either current
distribution $B$ use

$$
\frac{\eta k^2}{8\pi}\int_{-1}^{1}
\widehat B_\theta(\mu)^2\,d\mu ,
$$

where $\mu$ is the cosine of polar angle. Inversion symmetry makes
the Cartesian transforms at opposite directions equal. Compute with
$J_0$ and $J_1$ ring factors and 24 angular Gauss points. Subtract the
volume result from the projected one. The square here is unconjugated.
The corresponding squared magnitude supplies a separate check on
power for the projected source.

## Let the interior profiles respond

The six extra radial profiles vanish on both cylindrical walls. Their interior
flux coefficients $u$ have zero charge trace and zero projected
current. The routed solve eliminates them by minimizing the material
form $M$ at fixed retained polarization $p$. Partition $M$ into blocks
for $p,u$. Write the actual local logarithmic coupling as
$J^T(L_p p+L_u u)$, using $\log(r/a)/(2\pi)$ throughout the annulus.
For a profile $g(x)$ vanishing at both walls,
$\int_1^{b/a}g'(x)\log x\,dx=-\int_1^{b/a}g(x)\,dx/x$.

[Change just this one term](relax.py), leaving the radiating current,
charges and radial kernel unchanged as operators. Stationarity of

$$
-2J^T(L_p p+L_u u)-(p,u)^T M (p,u)/\chi,\qquad \chi=\epsilon_r-1,
$$

gives $u=-M_{uu}^{-1}(M_{up}p+\chi L_u^TJ)$. The routed model omits
the second forcing term. Substitution gives the magnetic coupling
$L_p-L_u M_{uu}^{-1}M_{up}$ at the original material minimum, and
an extra contribution to **routed minus modified** impedance

$$
-j\eta k\chi J^T L_u M_{uu}^{-1} L_u^T J .
$$

Re-solve the full symmetric problem for the remaining currents to
measure the subsequent readjustment. This trial changes the local
axial coupling only. It supplies a test of the mechanism without a
fit to the terminal impedance.

With unrestricted radial profiles and negligible axial gradients the
extra axial field can follow $\log(r/a)$ minus its area mean, preserving
the integrated axial current. Its squared norm gives the simple estimate

$$
-j\eta k\chi\,\frac{k^2(b^2-a^2)}{4\pi}
\left[\frac14-\frac{d^2\log^2 d}{(d^2-1)^2}\right]
\int J(z)^2\,dz,\qquad d=b/a.
$$

The bracket is the variance of $\log(r/a)$ weighted by cross-sectional
area. This estimate neglects the radial current needed when $J$ varies.
For both meshes it gives $-0.60525-j4.75087$ mΩ, within 0.0063 mΩ
of the six-profile response.

## Numerical checks and replay

The vector calculation uses cubic elements, 18 cells through the jacket
and 18 in each absorber on the 184-panel grid. The projected metal and
axial jacket cosine interaction agrees with the air matrix after
restoring its scalar term within 0.00031 mΩ. The vector sine integrals
agree with plane-wave quadrature within 0.00018 mΩ.

Repeat on 184 panels with quadratics and 12 wall cells, then use
quadratics and 18 wall cells on 296 panels. The fixed-current sum changes
by less than 0.0046 mΩ across those checks. The coarser quadratics
show a 6.34 mΩ discrepancy in the much larger individual sine integrals.
All outgoing contributions in the budget use the angular quadrature.

The [replay](check.py) uses the standard library. Regeneration needs
NumPy, SciPy, PyTorch and a C++17 compiler.

~~~sh
python -S -m experiments.sleeve.reaction.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.sleeve.reaction.study "$out/results.csv"
python -m experiments.sleeve.reaction.relax "$out/relax.csv"
python -S -m experiments.sleeve.reaction.check "$out"
~~~
