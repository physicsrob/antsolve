# Electrically small loops and tuned antennas

[Passive loop results](../../experiments/physics/small/README.md)

**Test an unpowered loop beside a driven dipole before changing Antsolve.**
A small numerical voltage around a closed path can dominate the entire
induced signal while barely disturbing the antenna’s input power.

## What we know

Antsolve’s [short-distance series](../../antsolve/solvers/integrals/pairs.py#L129)
evaluates the radiating part of the electric field kernel through eighth
order. All [33 driven polygons](../../experiments/solvers/default/README.md#radius-steps-and-small-loops)
had positive resistance and inductive reactance after translation.
[Focused tests](../../tests/test_solver_radiation.py) check the magnetic
dipole resistance limit down to a perimeter of $10^{-5}\lambda$. These
results concern lossless conductors driven directly.

[Burke, NEC-5 §2.4](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
identifies a different failure. The electrostatic field from a nearby
voltage-driven short dipole can be large, yet
$\oint\nabla\phi\cdot d\ell=0$. A residual voltage divided by the passive
loop’s $j\omega L$ can produce an apparent current growing as $1/f$.
The [coupled case](../../compatibility/validation/log.md#small-driven-and-parasitic-loops)
remains a proposed check here.

## First experiments

1. Place a 1 m dipole parallel to the near edge of a coplanar 1 m square,
   centered alongside it at 20 cm separation. Use perfect conductors of
   1 mm radius and a 1 V drive across the dipole’s central 10 mm. Lower
   frequency so the perimeter falls from $10^{-2}$ to $10^{-5}$
   wavelengths. Compare 8, 16 and 32 cuts per side, then uneven cuts.
   The near-edge midpoint current
   divided by frequency should tend to a finite complex limit. Measure
   the scalar and vector contributions to the tested loop voltage
   separately, using the same quadrature as assembly. A scalar residual
   exceeding 1% of the dipole’s inductive voltage would trigger investigation
   even if total power balances. Repeat at the same frequencies with a
   10 cm square, 0.1 mm loop wire radius and 2 cm spacing to test unequal
   scales.
2. For two coaxial perfect loops of equal radius separated by one radius,
   invert the two-port admittance from separate unit drives.
   Extrapolate the mutual reactance divided by $\omega$ and its
   spacing derivative toward the thin, circular,
   quasistatic limit. Compare with [Maxwell’s mutual inductance](https://dlmf.nist.gov/19.34)
   using the SI prefactor $\mu_0/(4\pi)$ on the Neumann double integral.
   Proposed targets are 1% for each and under 0.5%
   change on refinement. Vary polygon order separately from cuts per edge.
3. Tune a loop with a series capacitor and finite series resistance across
   the drive. Check the exact impedance increment against the [component
   law](../../antsolve/kernels/loads.py). Compare automatic frequency and
   shape derivatives with converged centered differences on a fixed mesh
   across resonance. Keep component and feed extents fixed.
   Require passive input and compare independently integrated radiation
   plus [load dissipation](../../antsolve/solvers/loading.py#L129) to input
   within 0.1%. Track radiation separately when losses dominate.

## A candidate remedy if the tests fail

The following derivation for ordinary free-space wire junctions is
untested. Separate circulating currents from those carrying charge. For
each signed graph cycle $q$, seek spline weights $u$ giving exactly
$(q_i,0,0)$ on interval $i$ in the local basis $1,\sin x,\cos x-1$.
In [pieces](../../antsolve/solvers/sinusoidal.py#L97), let $h_i$ be electrical
half-length, $d_i$ the central cosine coefficient and $r_i$ the code’s
logarithmic radius factor. The functional $A+C(1-\cos h_i)/\cos h_i$
on local coefficients $(A,B,C)$ annihilates each neighbor continuation.
Thus choose

$$
u_i = \frac{q_i}{1+d_i\,2\sin^2(h_i/2)/\cos h_i}.
$$

At vertex $v$ with endpoint signs $\sigma_i=\pm1$, the central term on
interval $j$ has outward slope $-q_j/(r_j\sum_{i\in v}\tan h_i/r_i)$
in electrical coordinates. Including all continuations gives

$$
-\frac{\sigma_j\sum_{i\in v}\sigma_i q_i}
{r_j\sum_{i\in v}\tan h_i/r_i}=0.
$$

Both end slopes vanish by Kirchhoff’s law, forcing constant current
for $0<h_i<\pi/2$ and positive radius factors.
Verify that identity and its geometry derivative on unequal spans and
shared edges before relying on it.

Use independent cycles and complementary tree columns. For uniform wires
in free space, assemble loop rows and columns directly from the vector
potential so $O(1/\omega)$ charge terms cannot swamp $O(\omega)$
induction. [The weak form](../../antsolve/solvers/integrals/edges.py#L79)
already separates these potentials. [Direct quadrature](../../antsolve/solvers/integrals/pairs.py#L34)
combines them. Scale trial and test functions by $(k\ell)^{-1/2}$ on
cycles and $(k\ell)^{1/2}$ on the complement for fixed reference length
$\ell$. Loads can change these orders. Transform the complete load
matrix and voltage drive too. Keep the components separate through
[recovery](../../antsolve/solvers/kernels.py#L562) and [radiation](../../antsolve/solvers/fields.py).
For pure circulation the integrated vector current is zero, so evaluate
the phase exponential minus one with `expm1` before summation.
[Merlini et al.](https://usncursi.org/archive/aps-ursi/2018/papers/1636.pdf)
offer projectors and hierarchical conditioning for dense wire meshes.
[Hofmann et al.](https://doi.org/10.1109/TAP.2023.3247896) explain why
excitation scaling also matters.

Qualification is modest work. Redoing assembly and differentiable field
recovery is substantial. Keep the present equations if these checks pass.
Real winding losses from proximity and capacitor parasitics need separate
physical models and measurements.
