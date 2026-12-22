# What is missing on a tight circular turn?

The [uniform-drive test](README.md#uniform-drive-on-a-circle) suppresses
charge. It exposes two effects of the axial magnetic field. The field
varies through the plastic even on a straight wire, and the current
crowds toward the inside of a turn. Both effects matter at a radius
of twice the outer wire radius.

This is a **research calculation**. The [trial](curvature.py) estimates
the missing impedance and heat from the *bare* wire. The installed
solver still uses its projected currents. We recorded the
[protocol](protocol.md) and [predictions](prediction.csv) before
computing the [coated control at 2.5b](holdout.csv).

| Major radius / outer radius | Original | Curvature only | Straight profile only | Both |
| ---: | ---: | ---: | ---: | ---: |
| 1.5 | 19.29 / 18.90 | 13.12 / 12.74 | 6.08 / 5.95 | 0.098 / 0.200 |
| 2 | 14.40 / 14.07 | 8.42 / 8.12 | 5.98 / 5.96 | 0.011 / 0.019 |
| **2.5, reserved** | **10.42 / 10.09** | **6.17 / 5.86** | **4.27 / 4.26** | **0.020 / 0.037** |
| 3 | 7.91 / 7.57 | 4.87 / 4.55 | 3.06 / 3.05 | 0.017 / 0.031 |
| 17.442 | 0.68 / 0.31 | 0.61 / 0.23 | 0.07 / 0.06 | 0.007 / 0.020 |

Each pair gives the relative errors in **complex coating shift / heat
at 1 V**, in percent of the [independent Maxwell calculation](torus.md).
At the reserved radius the trial predicted an extra
$0.0002534+j0.030276$ Ω and 113.25 µW at **1 A**. The actual missing
reactance was 0.030334 Ω. Both errors pass the 0.25% target after
renormalizing the heat. The test withholds one radius at the same
frequency and material. It does not establish accuracy for a charged wire.

## Propagate the bare field through the proposed jacket

Write $R$ for the major radius, $L=2\pi R$, $C=1/R$,
$h=1+Cr\cos\theta$ and $t=\log(r/a)$. The meridian angle starts
radially outwards. With metal current normalized to 1 A, let
$A=E_\phi/(-j\eta_0 k)$ and $U=Z_{\rm bare}/(j\eta_0 kL)$.
The uniformly driven boundary has $hA=U$. Set $w=\sqrt h\,A$.
The [meridian equation](torus.md) in vacuum becomes

$$
\partial_t^2 w+\partial_\theta^2 w
=\left[\frac{3(Cr)^2}{4h^2}-(kr)^2\right]w.
$$

The [bare metal data](source.csv) give
$I(\theta)=1+\sum_n c_n\cos(n\theta)$, with surface current
$I(\theta)/(2\pi a)$. Start on the outer side of the metal with

$$
w=\frac{U}{\sqrt h},\qquad
\partial_t w\simeq -\frac{\sqrt h}{2\pi}I(\theta)
-\frac{w}{2}\left[1-h^{-1}+(ka)^2\right].
$$

The first term is the magnetic jump. The derivative of the metric
gives the next term. For the bore use the leading cylindrical
wave term from $-ka J_1(ka)/J_0(ka)$, neglecting its curvature
dependence. Use cosine projection and fourth-order Runge–Kutta.
Double the 48 radial steps or raise the highest angular order from
two to four. These changes move the predicted increments by less
than 0.000049% and 0.0018%, respectively. Outward continuation can
amplify errors in harmonic $n$ by $(b/a)^n$. High orders can become
ill-conditioned.

Let brackets denote a cross-section average with weight
$r\,dr\,d\theta/S$, $S=\pi(b^2-a^2)$. The first response to contrast
depends on the two moments

$$
F=(\langle w^2\rangle,\langle |w|^2\rangle).
$$

The first uses reciprocity, the second dissipated work. The factor
$h$ of the volume measure is already inside $w^2$.

## Subtract what the routed solver already computes

The retained mean and four cosine harmonics have mass matrix
$M_{ij}=\langle h\cos(i\theta)\cos(j\theta)\rangle$.
At fixed integrated mean, its optimal radial perturbation in response
to a first harmonic of amplitude $p_1$ is
$-Cp_1(r-\langle r\rangle)/2$. Eliminate it by subtracting
$C^2\operatorname{Var}(r)/4$ from $M_{11}$. This uses a continuous
radial profile in place of the six interior shapes. The
[local inductances](../../../antsolve/solvers/joint/_jacket.py) give
the source, with $d=b/a$,

$$
g_0=U-\frac{\langle t\rangle}{2\pi},\qquad
g_1=-c_1\frac{\langle r\rangle}{8\pi a}
\left(1-\frac{3}{1+d+d^2}\right),\qquad g_{i>1}=0 .
$$

Compute $P=(g^T M^{-1}g,g^\dagger M^{-1}g)$. Across all five radii
this predicts the [installed slopes at air](source.py) within 0.00082%.
Use $D=F-P$. For a straight uniform current at the same $U$ and $k$
set $C=c_1=c_2=0$ and call the result $D_0$. The **curvature increment**
is $D-D_0$ and vanishes in that straight limit. In the static straight
case both components of $D_0$ become the [known log-radius variance](../reaction/README.md)
$\operatorname{Var}(t)/(4\pi^2)$.

## Include the mean polarization acting on itself

The straight mean also has a second-order interaction. The zero angular
mode of the static cylindrical Green potential changes from its value on
the metal by $-\max(t,t')/(2\pi)$. This follows from the azimuthal
average of log distance between two circles. Use the leading straight
field $v=U-t/(2\pi)$. With $p(y)=\langle v\,1_{t<y}\rangle$ and
$Q(x)=(x^2,|x|^2)$, the double area average with this kernel becomes

$$
H=-\frac{1}{2\pi}\int_0^{\log d}
\left[Q(\langle v\rangle)-Q(p(y))\right]dy .
$$

Indeed $\max(t,t')$ integrates the indicator that at least one log
radius exceeds $y$. Use the **straight profile increment**
$D_0+k^2 S(\chi H_1,2\Re(\chi) H_2)$ with $\chi=\epsilon_r-1$.
The factor two in heat comes from the cross term in the squared
field. This approximates one local contribution at second order.
It omits higher scattering orders and curvature in the feedback.

For either increment $(X,Y)$ add $j\chi\eta_0 k^3 LS X$ to impedance
and $-\Im(\chi)\eta_0 k^3 LS Y/2$ to heat at 1 A. Divide the resulting
heat by the new squared impedance magnitude for 1 V. Independent
[small tests](test_curvature.py) use Bessel functions, the static
variance, direct double integration, frame reversal and agreement
of forward and reverse derivatives with centered differences.

## What this says about the square

A [scale estimate](bend.py) assigns the discrepancy on a full circle
as a local series impedance per unit length on the four corners only.
Use $R=2b$, the actual frequency and the lossless material of the
[square](../../../research/validation/roundloops/model.py). The
first-order impedance change under this hypothesis is

$$
\delta Z=\frac{\Delta Z_{\rm circle,ref}-\Delta Z_{\rm circle,routed}}{2\pi R}
\int_{\rm corners}(I(s)/I_{\rm port})^2\,ds .
$$

The unconjugated square follows from the stationary impedance reaction.
Use three Gauss points per arc panel to integrate this quartic exactly.
The [results](bend.csv) give 9.74 mΩ of extra reactance near the
modeled zero at $x=L/\lambda_0=0.96197449$ and 14.13 mΩ at
$x=1.01678$. The first case changes susceptance by $-0.000723$ mS.
The adjacent trial and zero in the [loop search](../../../research/validation/roundloops/solves.csv)
give a slope of about $-97.5$ mS per unit $x$, so the predicted
change in the zero is about $-0.0000074$. The [near-zero reading](../../lab/independent/landmarks.csv)
lies 0.00920 above the modeled zero with an allowance of 0.00983.

This estimate isolates the scale of one hypothesized local magnetic
error. It cannot bound the overall error or correct the measured
reconstruction. Currents vary along the four bends, which also carry
charge and couple to nearby straight wire. No such source exists on
the uniformly driven circle.

## What a general correction would need

* A vector formulation must recover the axial and transverse fields
  with both angular phases, axial variation and charge potential.
  At a change of curvature the fields must continue through the joint.
  A local torus cannot supply the missing longitudinal derivatives
  or the fields from the neighboring sections.
* Add the missing **bilinear** reactions to the coupled metal and
  polarization system before eliminating the interior profiles.
  Subtract the reactions already present, including the axial
  inductance and the radial-current term. Preserve reciprocal
  coupling, continuity, exact neutrality, and the common radiating
  source. Recompute heat from the resulting field, checking passivity
  and the total work balance.
* Test straight wires, varying curvature, open ends, local feeds and
  interactions independently. Compare finite contrast on a bent,
  charged wire with an independent solution and verify material and
  geometry derivatives. The scalar correction here has no such
  qualification and does not enter Antsolve.

## Reproduce

The [score](check_turn.py) reads the archived files with the standard
library. Generate the original circle controls as in the [main study](README.md#reproduce).
Use the same temporary directory for the commands below.

~~~sh
python -S -m experiments.sleeve.periodic.check_turn
python -m unittest experiments.sleeve.periodic.test_curvature
python -m experiments.sleeve.periodic.source "$out/source.csv"
python -m experiments.sleeve.periodic.predict "$out/source.csv" "$out/prediction.csv"
python -m experiments.sleeve.periodic.circle "$out/holdout.csv" --holdout
python -m experiments.sleeve.periodic.bend "$out/bend.csv"
python -S -m experiments.sleeve.periodic.check_turn "$out"
~~~
