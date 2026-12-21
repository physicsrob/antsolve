# What changes if the insulation can polarize at both open rims?

Allowing charge on the annular dielectric ends raises the wide
dipole's reactance by **0.4745 Ω** at $L/\lambda=0.422578$.
With both ends blocked the static prediction is +0.0254 Ω. Resolving
the radial profiles and allowing the ends to polarize gives +0.5002 Ω.
Full Maxwell gives −0.0494 Ω. The smaller error with the ends blocked
comes from cancellation. Neglecting propagation raises reactance,
while suppressing the end charges lowers it.

Use $\epsilon_r=2.3-j0.01$. Each shift is the difference between
coated and bare impedance at the same frequency. Start with the
[static control](../static.py) on the routed mesh and
subtract the [axial Maxwell shift](../axial/). Then refine the radial
space with the ends still blocked, and finally enable both end faces.
The first three numerical columns sum to the last, up to rounding. Entries
are in **mΩ** on 324 axial panels with 48 radial panels after refinement.

| Dipole | Blocked shift error | Radial refinement | Allow end charges | Final static shift error |
|---|---:|---:|---:|---:|
| Wide 203.2 mm | −53.532 + j74.424 | +0.092 + j0.372 | +116.002 + j474.482 | +62.563 + j549.278 |
| Short 500 mm | −16.139 − j22.098 | +0.015 + j0.043 | +24.365 + j78.778 | +8.241 + j56.723 |
| Long 20 m | −0.4748 − j3.3278 | +0.0003 + j0.0019 | +0.4775 + j3.4105 | +0.0029 + j0.0847 |

The final column agrees with an [independent meridian calculation](../dynamic/)
of static minus full Maxwell to within **0.058 mΩ** in all three cases.
It retains separate metal mesh errors from the two solvers. On the
long dipole that discrepancy matters. Use the meridian result
$+0.0076+j0.1210$ mΩ to isolate propagation there, since it uses
an identical bare operator for both solutions.

At 1 V the error in total heat relative to the axial reference changes
from +0.832% to +0.926% on the wide dipole, +0.186% to +0.457% on
the short one and −0.0176% to +0.0021% on the long one when restoring
the end charges at fixed radial resolution. These results concern
straight continuous coatings ending flush with open metal rims.

## A controlled change to the bound charges

Use the [straight open dipoles](../axial/) with a continuous jacket,
air in the bore and a uniform 1 V peak drive. Keep the retarded metal
problem, voltage span, dielectric properties and all cylinder interactions
fixed. Enlarge only the space of static polarization fields. The annuli
are **dielectric faces**. Neither closes the metal nor carries a prescribed
free charge.

For metal radius $a$, write $x=r/a$, $y=z/a$, $d=b/a$. Use a piecewise
linear axial function $u(y)$ and continuous piecewise quadratics
$w_j(y)$ with

$$
2\pi r P_r = u-\sum_j g_j(x) w'_j(y),\qquad
2\pi r P_z = \sum_j g'_j(x) w_j(y).
$$

The divergence vanishes in the material, including across element
boundaries. Use $g_0=(x^2-1)/(d^2-1)$ and span all remaining continuous
piecewise quadratics that vanish at $1,d$. In measures
$dz\,d\phi/(2\pi)$ on the two cylinders and $dr\,d\phi/(2\pi)$ on
the annuli, the charge densities are

$$
-u,\quad u-w'_0,\quad
-\sum_j g'_j w_j(y_{\rm left}),\quad +\sum_j g'_j w_j(y_{\rm right}).
$$

Their sum integrates to zero for every basis function. Setting all
endpoint values to zero gives the [blocked-end trial](../radial/)
with a finite element radial basis. Free endpoints permit
independent piecewise linear charge on each annulus. The change in
the outer cylinder trace preserves total neutrality.

[Eliminate](flux.py) only the interior coefficients of the
profiles vanishing on both walls. In $dx/(2\pi x)$, diagonalize their
mass Gram relative to their derivative Gram. Their derivatives are
already orthogonal to $g'_0$ because $g'_0/x$ is constant.
Each normalized mode of eigenvalue
$\lambda$ gives one axial block $M+\lambda K$ with $M,K$ the mass and
stiffness of the quadratic basis. A banded solve leaves two endpoint
coefficients per mode. The condensed form gives the material
energy including the eliminated fields for the heat integral.

[Append Coulomb interactions](coulomb.py) to the two cylinder blocks.
At normalized meridian separation $s$ and radii $x,x'$ the angular
mean kernel is
$K(1-s^2/f)/(2\pi^2\sqrt f)$, $f=s^2+4xx'$, with $K$ the complete
elliptic integral in parameter notation. Evaluate with the complementary
parameter. Use the [diagonal and shared-edge transformations](../../assembly/feed/kernel.py)
on each face and cubic clustering toward the common corner between
an end face and a cylinder. Restore the length scale $a$ in both
the Coulomb and material terms. The [driven solves](study.py) supply
these arrays to the same jacket elimination for each member of a pair.

## Why does the resistance change?

For real $\epsilon_r>1$, admitting more polarization fields cannot increase
the minimum electrostatic energy at prescribed free charge. This
predicts a nonnegative change of reactance for a fixed **real**
current distribution because the electrostatic part of impedance has
the factor $-j$. A radiating dipole has complex currents that also
change when the two ends polarize. Normalize the two metal current
vectors $i_0,i_1$ to unit port current. With reciprocal impedance
matrices $A_0,A_1$ and a common voltage test $w$, $A_k i_k=Z_k w$,
$w^T i_k=1$ imply
$Z_1-Z_0=i_0^T(A_1-A_0)i_1$ without conjugation. Even a purely
imaginary matrix difference can change resistance.

For the wide dipole on 184 axial panels the lossy end correction is
$116.031+j474.599$ mΩ. Of the resistance change, **114.004 mΩ** comes
from altered radiation by the metal and **2.027 mΩ** from jacket
dissipation. Each resistance uses $2P/|I_{\rm port}|^2$ with peak
phasors. With loss removed the correction is still
$114.123+j475.241$ mΩ, all of its real part accounted for by
radiation. The static model has no independently radiating
polarization currents.

## Numerical checks

* [Unit controls](test_endfaces.py) recover the ordinary cylinder
  charge map with blocked ends, test neutral charge for every trial
  function and check material energy for constant radial flux plus
  uniform axial polarization. The Coulomb self-interaction of a
  uniformly charged annulus agrees to $10^{-9}$ relative with the
  difference of two disks integrated independently along chords.
* Prescribe opposite unit charges immediately under one rim on
  adjacent half-radius intervals on a tube of length $64a$. For
  both radius ratios, blocked and open-face energies fall inside
  their respective [complementary bounds](../principle/) at 12 cuts
  and exterior reach $64a$. The variational test fields extend by
  zero beyond the far plane, so the bounds also cover a jacket
  terminating there.
* On the wide 184-panel mesh, increasing end quadrature order from
  16 to 24 at 32 radial panels moves the complex correction by
  less than $10^{-5}$ mΩ. Then increasing radial panels from 32 to
  48 moves it by 0.00066 mΩ. The wall grading is cubic on each
  half of the thickness. The routed mesh controls keep their own
  metal and cylinder quadrature orders.

The table gives **open minus blocked** impedances in mΩ with
$\epsilon_r=2.3-j0.01$ and 32 radial panels. First use the
[original cubic meshes](../axial/routed.py). Then split each arm
evenly and grade its two halves toward the rim and drive edge
respectively, using fourth powers on the two shorter dipoles and
fifth powers on the long one. Grade each half of the drive
quadratically toward its edge. Use 48 then 72 panels per half arm,
24 then 36 over the full drive and cylinder order 10 then 12.

| Axial panels | Wide | Short | Long |
|---|---:|---:|---:|
| 184 cubic | 116.031 + j474.599 | 24.411 + j78.925 | 0.506 + j3.617 |
| 296 cubic | 116.009 + j474.511 | 24.377 + j78.816 | 0.485 + j3.465 |
| 216 graded | 116.002 + j474.484 | 24.367 + j78.782 | 0.478 + j3.411 |
| 324 graded | 116.002 + j474.481 | 24.365 + j78.778 | 0.477 + j3.411 |

Changing from 216 to 324 graded panels moves every correction by
less than 0.004 mΩ. At 324 panels, changing radial panels from 32 to
48 moves each correction by less than 0.001 mΩ. These are convergence
checks on the end correction. They do not bound the total impedance.

## Replay

`--routed` selects the blocked electrostatic control with the six extra
radial profiles on the routed metal. The [driven 3D solver](../axial/README.md)
also retains annular charge and propagation.

Run from the checkout with NumPy, SciPy, PyTorch and a C++17
compiler. The radial argument counts panels **per half thickness**.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.endfaces.test_endfaces
python -m experiments.sleeve.endfaces.study wide short long --mesh edge close rims --radial 16
python -m experiments.sleeve.endfaces.study wide short long --mesh finer --radial 16 24 --routed
python -m experiments.sleeve.endfaces.study wide --mesh edge --radial 16 24 --order 24
python -m experiments.sleeve.endfaces.study wide --mesh edge --radial 16 --lossless
~~~
