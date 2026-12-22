# The field through a finite jacket

[Measurements](README.md) · [Fixed comparisons](protocol.md)

## One magnetic component

Use peak phasors with $e^{j\omega t}$. A straight dipole coaxial with a
circular annulus and either axial drive is rotationally symmetric. In the
excited polarization the only magnetic component is $H_\phi$. Define
$Q=2\pi r H_\phi$ in amperes. It is even in $z$, so the computation uses
only $z\ge 0$. In a source-free region,

$$
(E_r,E_z)=\frac{\eta}{2\pi j k r\epsilon_r}
(-\partial_z Q,\partial_r Q).
$$

The [meridian solver](../../../antsolve/solvers/axial/_meridian.py)
uses real continuous test functions $v$ on each connected part of the
domain. The complex symmetric form on the upper half is

$$
A(v,Q)=\int \left[
\frac{\nabla v\cdot\nabla Q}{\epsilon_r}-k^2 vQ
\right]\frac{dr\,dz}{r}.
$$

Keep $Q$ continuous across air and dielectric interfaces. The weak
equation supplies the corresponding continuity of the normal derivative
divided by permittivity. This includes the *ends* of the annulus. Its
start and end in $|z|$ need not coincide with the feed or the tips.

A continuous PEC sheet has distinct inside and outside traces, joined
at each open rim. A pair of rods instead removes all cells inside the
solid metal. The two traces coincide in air across the physical gap
and above the tips. A physical source has a direct contribution to its
work voltage. See the [port equations](../../physics/feed/method.md#the-magnetic-field-solve)
and [source implementation](../../../antsolve/solvers/axial/_feed.py).
The output is normalized to one volt in either case.

## Mesh and exterior

Every metal edge, source radius, drive boundary and jacket edge lies on an
element boundary. The tensor-product elements are cubic in each coordinate.
At $r=0$ impose $Q=0$ and replace each surviving first-cell radial Lagrange
function $L_i(u)$ by $u L_i(u)/u_i$ on the unit cell. This preserves every
nodal value and ensures $Q=O(r^2)$ at the axis. Use seven Gauss points in
each dimension for the operator.

| Level | Initial step near an edge, in wire radii | Growth factor | Nominal cells per wavelength | Cells per absorbing layer |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.01000 | 2.70 | 10 | 9 |
| 2 | 0.00150 | 2.35 | 14 | 12 |
| 3 | 0.00035 | 2.05 | 18 | 16 |

The nominal spacing uses the free-space wavelength. Check the actual
largest radial or axial cell width $h$ occupied by the jacket and
require $s=k h \sqrt{|\epsilon_r|}\le\pi/2$. The complex magnitude
also accounts for attenuation. A long high-permittivity sleeve may
need a higher level even when a short collar of identical material fits.
Failing at level three means the available meshes cannot resolve that
material and geometry. No automatic changes to the grid occur as
permittivity varies.

To calibrate this screen, consider interpolating one traveling or
decaying plane wave along a cell. In the unit coordinate $u$ the
maximum of $|u(u-1/3)(u-2/3)(u-1)|$ is $1/81$. With a wave number
component no larger than $k\sqrt{|\epsilon_r|}$, the fourth derivative
is bounded by $s^4$ times peak amplitude. The cubic interpolation
remainder is therefore at most $s^4/(24\cdot81)$ times that peak,
about 0.313% at the limit. Evanescent near fields, corner singularities
and accumulated propagation errors still require refinement checks.

Beyond the outermost physical boundary in each direction leave half a
free-space wavelength of air, then stretch the next $w=0.6\lambda$.
Within that layer, for fractional distance $t$, use
$\tilde x=x-2jw t^3$, with $d\tilde x/dx=1-6jt^2$. Replace the radial
coordinate in the integration weight too. With this phasor convention
an outgoing wave decays on the complex path. The outer boundary has zero
normal derivative. [Teixeira and Chew](https://cpb-us-w2.wpmucdn.com/u.osu.edu/dist/3/8508/files/2021/01/cylsphpml.pdf)
derive cylindrical absorbing media by complex coordinate continuation
using the opposite time convention.

A [vacuum test](../../../tests/axial/test_axial.py) prescribes the outer
normal flux of the analytic wave $Q=r^2\cos z$ at $k=1$. It compares the
computed field with $\tilde r^2\cos\tilde z$ on the whole grid, including
the corner where both coordinates are stretched. A separate test compares
elimination on an irregular cutout with a dense complex solve.

## Solving without a full dense matrix

[Split a rectangular set of elements](../../../antsolve/solvers/axial/_fronts.py)
in two along its longer dimension. Repeat until each group spans at most
three by three cells. A node becomes internal when all cells that touch
it belong to that group. This rule includes duplicated traces, attached
dielectric corners and regions removed for solid rods.

A group receives the two child matrices and their transformed loads.
Assemble the two interfaces together, adding each original source value
once at its first internal occurrence. With internal nodes $i$ and
remaining interface nodes $b$, solve

$$
A_{ii}[T,\,d]=[-A_{ib},\,f_i].
$$

Pass $A_{bb}+A_{bi}T$ and $f_b-A_{bi}d$ to the parent. Recover
$Q_i=d+TQ_b$ on descent. The uppermost group has no remaining interface.
Evaluate the reported residual in the original uncondensed equations
before the source voltage normalization. Its denominator is the norm of
the original assembled load. Reject a nonfinite ratio or one exceeding
$10^{-4}$. The largest [recorded control](roots.csv) is
$6.12\times10^{-7}$. In the lossy level-one dipole, moving the jacket
start to just $10^{-13}$ m beyond the drive edge creates an axial sliver.
Before this guard the solver returned plausible positive work with
relative residual 0.02885. The [regression test](../../../tests/axial/test_axial.py)
now requires rejection. A low algebraic residual still leaves the
question of spatial convergence open.

A first memory check precedes connectivity allocation. Count actual
interface sizes before forming any dense block. The working estimate
reserves storage for factors, transfer matrices and their derivatives,
plus scratch for the largest dense solve. The per-matrix cap also covers
the field grid and stacked element work arrays.

## Heat and material derivatives

For both halves together, normalized to the same one-volt peak,

$$
P_{\rm jacket}=\frac{\eta}{2\pi k}\operatorname{Im}(1/\epsilon_r)
\int_{\rm upper\ jacket}\frac{|\partial_r Q|^2+|\partial_z Q|^2}{r}
\,dr\,dz .
$$

Reconstruct derivatives at six Gauss points per direction in every
material cell. This independent evaluation of the stiffness form sums
nonnegative samples for passive media. PyTorch differentiates the local
matrices, elimination, field recovery and voltage normalization. Even at
$\epsilon_r=1$, a geometrically present annulus retains its derivative.
An omitted annulus has no material cells.

Before applying the requested drive voltage, require finite current,
nonnegative supplied power $P=\operatorname{Re}(I)/2$ and finite
nonnegative heat. Stop if heat exceeds $P$ by more than
$0.001 P + 64\epsilon_{\rm mach}|I|/2$. This allows a 0.1% imbalance
plus roundoff on the scale of apparent power for nearly reactive
loads. The [flux study](../flux/) also measures radiated power
independently.

The study differentiates along $\epsilon_r(t)=2.3-0.1j+(1-0.3j)t$.
Complex admittance is analytic in permittivity on this fixed mesh.
Heat contains conjugated products and an explicit loss factor. Use its
real directional derivative. Compare forward and reverse results with
centered steps 0.006 and 0.003, cancelling the leading squared-step term.
