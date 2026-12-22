# Where a round wire meets a conductor

[Existing junction](../../experiments/physics/attachment/README.md) ·
[Resolved bond](../../experiments/physics/bond/README.md)

**Recommendation.** First isolate the current flowing through a passive
metal bond. Then introduce a feed with a specified return conductor, gap
and reference plane. A [coaxial pin emerging through a clearance hole](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2001RS002566)
and a rod welded to a roof have different electrical connections.
Both can look like a [line ending at a patch center](../../antsolve/surfaces.py#L225).

## What the box already tells us

[Burke, NEC-5 §3.1, Figs. 3.1.3–4](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
compared a 60 mm monopole of radius 0.8 mm on a 100 mm conducting cube
at the center and 51.5 mm toward a corner. At 1,140 MHz the centered
[Antsolve result](../../experiments/solvers/default/evidence/box-power.csv)
with 16 wire intervals and a 21 × 21 top gives 44.87 + j11.27 mS and
3.03% excess radiated power. The [digitized curve](../../compatibility/validation/evidence/box.csv)
reads about 44.5 + j0 mS. Energy conservation rules out the power result
for this lossless model. The discrepancy in susceptance has several
possible causes.

Burke transcribed the [original measurements](https://doi.org/10.1109/TAP.1987.1144172)
and we sampled his plots. Their uncertainty is unknown. The experiment
used a 780 mm square ground plane. Burke and [our fixture](../../experiments/solvers/validation/cube.py)
use an infinite plane. Our 7.5 mm impressed voltage span is a modeling
choice. Keep it fixed during refinement and study the experimental feed
and finite plane separately.

## A diagnostic before changing the equations

Antsolve [integrates radial spreading](../../antsolve/solvers/contact.py#L42)
in the [electric wire tests](../../antsolve/solvers/surfaces.py#L24).
The magnetic patch rows retain the historical model. The
[far field](../../antsolve/kernels/mixed.py#L238) radiates area-weighted
patch-center currents. Freeze one solution and integrate the same
bilinear and radial reconstruction used in the wire tests into the
far field, including its image. Replace the corresponding moments once.
If excess power persists, changing the projector alone cannot cure it.
The [direct quadrature tests](../../tests/test_solver_surface_contact.py)
check the chosen electric integral, leaving this issue open.

## Proposed bond

Start with a thin, perfectly conducting tube normal to a flat face,
joined along a circle of radius $a$. Use a common Galerkin electric field
equation on the tube and [triangulated surface](conducting-surfaces.md).
Keep ordinary sheet currents outside the circular footprint with zero
normal flux across its rim. Following
[Marasini §8.2, eqs. 8.22–23](https://research.tue.nl/files/3078573/200810844.pdf#page=152),
give a wire basis carrying $I$ away from the face a continuation on the
annulus $a\le r\le b$,

$$
\mathbf K(r)=\hat{\mathbf r}\frac{I(r-b)}{2\pi r(b-a)}.
$$

The inward current at $a$ is exactly $I$. This mode vanishes at $b$,
where ordinary sheet functions can still carry current. Its integrated
surface divergence is $+I$, balancing $-I$ on a wire mode tapering to
zero. This permits distributed charge and removes artificial line charge
at the seam. Use the same combined function for testing, excitation and
field recovery. Replace the [self-link](../../antsolve/kernels/wire.py#L71)
that currently enforces a [zero end slope](../../antsolve/solvers/sinusoidal.py#L97).

**High difficulty.** The cylindrical and annular integrals share a rim.
Extract the static $1/R$ singularity before integrating the bounded
remainder. Test sensitivity to the numerical support
$b$ independently of physical radius $a$. A circular mode can miss
azimuthal crowding at oblique bonds or edges. Compare against an explicit
surface mesh of the tube and seam before extending to those geometries.

## Tests that could reject it

1. **No feed.** Use the [half-wave coaxial cavity](https://uspas.fnal.gov/materials/21onlineSBU/PILA/Lecture%203%20-%20Yakovlev.pdf#page=61)
   shorted at both ends. With $z=0$ at one end, $kL=\pi$ and
   $e^{j\omega t}$, the exact fields are
   $H_\phi=I_0\cos(kz)/(2\pi r)$ and $E_r=-j\eta I_0\sin(kz)/(2\pi r)$.
   Project the corresponding currents on both cylinders and end plates.
   At $z=0$ the plate carries $-I_0\hat{\mathbf r}/(2\pi r)$ into the wire.
   Apply the raw electric field operator without inverting it at resonance.
   Require normalized tangential field residuals and exterior radiation
   to approach zero while interior fields converge to the nonzero mode.
   Compare with a fully meshed inner cylinder to isolate thin-wire error.
2. **Driven antenna.** Excite a wire away from its bond and exchange drives
   with a nearby dipole. Require reciprocal transfer impedance, zero net
   real flux around the passive bond and global power balance. Refine
   wire, surface and quadrature independently. Compare radius gradients
   on fixed connectivity against centered differences and the resolved
   tube. Reject persistent dependence on $b$ or inconsistent gradients
   even if total power balances. Then revisit both box placements.
