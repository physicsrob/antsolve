# Where does the power go at the air–earth interface?

Use 300 MHz, $k = 6.283185308(300/299.8)$ rad/m, $\eta=376.73$ Ω,
and peak phasors with $\exp(+j\omega t)$. All currents are prescribed
before comparing powers. Hold the currents fixed in height derivatives.

## Two panels

Reuse the [registered panels and media](../../assembly/ground/protocol.md).
Use the surface solver's sky radiation and both through-plane fluxes
for the four edge-current vectors $(1,0),(0,1),(1,1),(1,j)$ A.
Recover all three Hermitian power matrices by polarization.

Compare the fluxes separately to the archived angular calculation and
the sum to work from the independent spatial calculation. Require
agreement for **every complex mixture**, including the weakest work
mode. Use the earlier floored Rayleigh quotients with a 1 µW floor.
Require each flux within 1%, total imbalance within 0.1%, and no power
below −1 nW at unit current norm. Drop interference, then separately
drop the evanescent component. Each change must break the balance
criterion for both lossy materials.

Also move the two panels straight up together. Compare the derivative
of total output to that of the archived spatial work. Bound the worst
absolute derivative error at unit current norm by 3% of the spatial
derivative matrix norm, with a 1 µW/m floor. Use the spectral norm here
because the derivative can change sign. Propagating transmission must
have zero derivative to 0.03 µW/m for any such current.

## A vertical round conductor

Use a 1 mm radius open cylinder with two equal straight panels and a
triangular axial pulse. It is centred at height $h=55$ mm and extends
$L=40$ mm above and below the centre. The current crosses each ring
uniformly, rising linearly from zero at the lower end to 1 A at the
centre and back to zero at the top. Compare soil, seawater and a
lossless lower medium of relative permittivity four.

The TE transform is identically zero. The TM transforms follow by
Fourier transformation of the triangle in height and the ring average
in azimuth. With $u=\sqrt{1-\mu^2}$ and $\mathrm{sinc}(t)=\sin(t)/t$,

$$
B^\pm = -u L J_0(k a u)\,\mathrm{sinc}^2(k\mu L/2)
\exp(\pm j k \mu h).
$$

Integrate $|B^++r_p B^-|^2$ and $(1-|r_p|^2)|B^-|^2$ over
$0<\mu<1$, and $-2\operatorname{Im}(r_p)|B^-|^2$ over
$\mu=-jx,\ 0<x<\infty$, with measure $dx$.
Use $r_p=(\epsilon\mu-v)/(\epsilon\mu+v)$,
$v=\sqrt{\epsilon-1+\mu^2}$ on the outgoing branch.
Multiply each by $\eta k^2/(16\pi)$.
Differentiate the integrands using
$\partial_h B^\pm=\pm jk\mu B^\pm$. In particular the propagating
transmission is invariant under the height shift. In a lossless
lower medium the evanescent contribution ends at $x=\sqrt{\epsilon-1}$.

Require the installed powers within 1% of this one-dimensional calculation
with a floor of 1 µW. Require the three translation derivatives within
3% using a 1 µW/m floor. Check agreement between forward and reverse
derivatives separately in the installed tests. In both fixtures compare
order 8 to 12 and keep final changes under half each applicable budget.
Retain unresolved results and separate any additional refinements.
