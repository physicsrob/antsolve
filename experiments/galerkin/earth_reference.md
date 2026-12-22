# An independent solution for a horizontal tube above ground

The [experiment](../solvers/default/ground-protocol.md) specifies the geometry,
source, samples and tolerances. The [reference implementation](earth_reference.py)
uses NumPy and SciPy. It imports neither Antsolve nor a ground table. All
currents are longitudinal and uniform around each cross section. The check
tests this thin-wire model, including the finite drive width. It cannot
validate soil parameters, feed hardware or current crowding.

## Reflected field

Use the [free-space open tube](reference.md) with half length as the unit of
distance. Denote the dimensionless wavenumber by $K$, radius by $a$, height
by $h$ and free-space impedance by $\eta$. The tube runs along $x$. Use
$\exp(+i\omega t)$ phasors and relative permittivity
$\epsilon=13-i\,59.96(299.8/300)0.005$. The ground occupies $z<0$.

Expand the reflected Green function in upward TE and TM waves, following
[MIT 6.635, layered Green functions](https://ocw.mit.edu/courses/6-635-advanced-electromagnetism-spring-2003/be2e3d960ea741a50e6247c590739de2_Mar03.pdf)
with the opposite time convention. Integrate over azimuth $\phi$ and vertical
direction cosine $\mu$. Use $\int_0^1 d\mu$ for propagating waves and
$i\int_0^\infty ds$ with $\mu=-is$ for evanescent waves. Define

$$
v=\sqrt{1-\mu^2},\quad b=\sqrt{\epsilon-1+\mu^2},\quad
r_s=\frac{\mu-b}{\mu+b},\qquad
r_p=\frac{\epsilon\mu-b}{\epsilon\mu+b}.
$$

Choose the outgoing or decaying root for $b$. For a perfect conductor use
$r_s=-1$, $r_p=1$. The horizontal projection of the TE vector is the same
for both directions. The horizontal projection of the TM vector changes
sign on reflection.

For odd mode $n$ and $q=K v\cos\phi$ the current transform including
the circular average is

$$
B_n=\pi n\,\frac{J_n(q)}{q}J_0(a\sqrt{K^2-q^2}).
$$

Use $I_0$ for imaginary arguments of $J_0$. Add the following matrix
integrand to the free-space operator, with $A=\eta K^2/(32\pi^2)$,
$S=\sin^2\phi$ and $C=\cos^2\phi$.

$$
4A\,B B^T e^{-2iK h\mu}(S r_s-C\mu^2 r_p).
$$

Integrate over a full turn, using quadrant symmetry. No conjugation enters
the reaction. The high modes of the current remain in the free-space
operator. Only the reflected field, smooth at the tube, uses a shorter
expansion. Check the perfect-plane result against the negative mutual
impedance of [two parallel tubes](pair_reference.md).

## A separate energy check

Solve for the mode amplitudes $c$ with the same uniform one-volt drive as
in free space. Multiply each of the following factors by $A|B^T c|^2$ and
integrate in real $\mu$ or $s$ and azimuth. Write $U=e^{iKh\mu}$.

| Power | Factor |
| --- | --- |
| Air, propagating | $S\lvert U+r_s/U\rvert^2+C\mu^2\lvert U-r_p/U\rvert^2$ |
| Soil, propagating | $S(1-\lvert r_s\rvert^2)+C\mu^2(1-\lvert r_p\rvert^2)$ |
| Soil, evanescent | $-2e^{-2Khs}(S\operatorname{Im}r_s+Cs^2\operatorname{Im}r_p)$ |

The last term is the normal flux from interference of the downward and
reflected evanescent waves. Omitting it breaks the power identity near
the soil. Compare the sum of all three integrals with half the real part
of the source current. For the two complex field samples multiply the
free-space amplitudes by the corresponding TE or TM combination, retaining
phase and the observation basis.

## Convergence

Cross 512 and 1,024 current modes with two reflection rules. Raise the
reflected expansion from 64 to 80 modes, azimuths per quadrant from 32
to 64, propagating Gauss order from 24 to 48, and evanescent order per
panel from 16 to 32. Split around the soil branch point and extend the
evanescent tail from $2K(h-a)s=40$ to 56.

The [additional ground tests](../solvers/default/ground-protocol.md#predictions-after-selecting-the-spectral-integral)
use the same operator and source. For the highly conducting medium also
split both integration axes at 0.04, 0.16 and 0.5 to resolve the TM
transition near grazing incidence.

In the [24 calculations](../solvers/default/evidence/earth-reference.csv)
the largest relative image error was below $10^{-14}$ and the energy
residual below $3\times10^{-14}$. The changes in impedance, the complex
field vector and air power were each below 0.001%. Run
`python -m experiments.galerkin.earth_reference` with a single BLAS thread.
