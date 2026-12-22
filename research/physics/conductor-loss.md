# How much power heats the metal?

[Solid wire and pair results](../../experiments/physics/loss/README.md)

**Check the resistance of a single metre of wire first.** There is a
suspected discontinuity in the historical skin-effect formula. Separately,
an accurate isolated-wire resistance can still underestimate heating on a
closely spaced feeder. These are predictions from the equations, pending tests.

## One round wire

Both solvers use [ZINT](../../antsolve/kernels/loads.py#L59) for a deck's
conductivity load. Antsolve [integrates the squared current](../../antsolve/solvers/loading.py#L116)
along each interval and uses the same impedance for the voltage drop and
the power budget. The [load tests](../../tests/test_solver_load_laws.py#L149)
use historical values for three conductivity ranges. Agreement establishes
the loading convention. Conservation of power can still hold with an
incorrect resistance. The [Python design path](../../antsolve/solvers/design.py#L68)
currently accepts lumped series loads only.

For a long solid nonmagnetic wire of radius $a$ and conductivity $\sigma$,
assume a slowly varying axial current with circular symmetry and negligible
displacement current in the metal. For $e^{j\omega t}$, let
$\delta=\sqrt{2/(\omega\mu_0\sigma)}$ and $z=(1+j)a/\delta$. The
[cylindrical diffusion solution](https://www.jpier.org/ac_api/download.php?id=10121503#page=3)
in the solid limit and its [large-argument expansion](https://dlmf.nist.gov/10.40.E1)
give the internal impedance in Ω/m.

$$
Z'=\frac{z}{2\pi a^2\sigma}\frac{I_0(z)}{I_1(z)}
=\frac{1+j}{2\pi a\sigma\delta}+\frac{1}{4\pi a^2\sigma}
+O\left(\frac{\delta}{a^3\sigma}\right).
$$

For wavelength $\lambda$ in metres, ZINT uses
$u=a\sqrt{2368.705\,\sigma/\lambda}\approx|z|$ and switches
approximations at $u=8$ and $u=110$. Above 110
it keeps only the first term. Losing the second predicts a downward
resistance step of about $1/(110\sqrt2)$, or **0.64%**, near 26.4 MHz
for a 1 mm **radius** wire at 58 MS/m. This concerns the metal resistance.
The resulting feed error depends on radiation and current distribution.

Probe both switches from either side with shrinking increments. Compare
values and slopes in frequency, radius and conductivity to independently
scaled complex Bessel functions. Hold wavelength conventions fixed.
Check $Z'\to 1/(\pi a^2\sigma)+j\omega\mu_0/(8\pi)$ through first order
at low frequency. If the steps vanish and slopes converge, retain ZINT.
Otherwise try a [continued fraction](https://dlmf.nist.gov/10.33.E2)
at fixed depth and a matched asymptotic expansion for Antsolve. This is
moderate work. Reject a new splice with inconsistent one-sided slopes
or negative dissipation. Preserve NEC-2 results.

## Where the scalar model ends

For skin depth small compared with wall thickness, radius and gap, use
[Smith's surface loss](https://doi.org/10.1063/1.1661474) with peak surface
current $\mathbf K$. Integrate $|\mathbf K|^2/(2\sigma\delta)$ over the
metal. For a long differential pair let $x=D/(2a)>1$, with axis spacing
$D$. Set $q=\exp(-\operatorname{acosh} x)$.
Squaring the [normalized angular profile](close-conductors.md) and
averaging gives the resistance multiplier over two isolated wires,
$1+2\sum_{m\ge1}q^{2m}=x/\sqrt{x^2-1}$, consistent with
[NBS equation 3.4](https://nvlpubs.nist.gov/nistpubs/Legacy/circ/nbscircular544.pdf#page=48).
At $x=2$ it is 1.155. At $x=1.1$ the single-cosine approximation
$1+2[2x/(4x^2-1)]^2$ gives 1.66 against 2.40. Check the derivative
with respect to $x$, $-(x^2-1)^{-3/2}$, too. In a separate test, drive both
wires in phase at the same current magnitude. Smith's measurements
distinguish these excitations from a universal spacing correction.

For general excitations solve for both wires' angular currents. Replace
the scalar skin load with a complex surface impedance and integrate the
same modes for heat. Adding both loads would count skin loss twice.
For an isolated tube first test the annular diffusion solution against
its DC resistance $1/[\pi\sigma(a^2-b^2)]$, with inner radius $b$,
and recover the solid limit when the wall spans many skin depths.
For coupled tubes, [Patel et al. §3](https://arxiv.org/pdf/1306.3011#page=3)
couple inner and outer surfaces in each angular mode. Extending this
cross-sectional approach through bends and ends is difficult. Test an
[electrically small loop](electrically-small.md), where even a small metal
resistance can dominate radiation, with measured wall thickness
and known joint resistance. Independently integrate radiation and compare
metal loss against measured input power less radiation and fixture losses.
If fixture uncertainty exceeds the predicted improvement, defer that claim.
