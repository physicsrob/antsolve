# Sampling the reflected plane waves

The [angular rule](../../../antsolve/solvers/joint/_spectrum.py) integrates
the real propagating and evanescent spectra above a homogeneous plane.
Its [point tests](protocol.md) isolate this part of the problem from the
choice of wire or sheet currents. They apply to the electric field of
prescribed current moments.

At order 10 the largest relative discrepancy against the
[separate Hankel contour or exact mirror](../../physics/earth/derivation.md)
was **6.19e−8 in the field and 9.22e−8 in its derivatives**. The
comparison covers all 15 planned cases and one extra lossless case.
Matched air gave zero reflection exactly. The largest movement on
refinement was 9.22e−8 in the angular calculation and 7.69e−8 in
the reference. The near-air tests required more reference nodes
than originally planned.

| Order 10 case | Propagating rays | Evanescent rays | Field error | Larger slope error |
| --- | ---: | ---: | ---: | ---: |
| Opposite arm tips over soil | 506 | 3,146 | 6.33e−10 | 1.92e−9 |
| Feed to support over soil | 506 | 3,146 | 1.27e−9 | 2.57e−9 |
| Feed to support over sea | 880 | 3,368 | 1.02e−10 | 2.49e−11 |
| Feed to probe 30 m away over soil | 594 | 59,648 | 7.38e−10 | 1.28e−8 |
| Near-grazing pair over soil | 502 | 102,526 | 7.01e−10 | 1.59e−8 |
| Lossless dielectric $\epsilon_r=4$ | 310 | 8,256 | 6.19e−8 | 2.32e−8 |

The first four rows use the actual doublet and support geometry for
the sampling bounds. Only point moments contribute to this check.
The probe illustrates the cost of horizontal separation near ground.
Body dimensions alone cannot determine the integration needed to
observe a field far to one side.

## The missed case

At $\epsilon=1+10^{-6}-10^{-6}j$ the [initial comparison](first.csv)
missed by 0.0808% in the field. The production rule changed by 0.0628%
on refinement. The independent contour changed by 0.667%. Neither
calculation was settled. Near air, contributions of order
$\sqrt{|\epsilon-1|}$ on either side of grazing can cancel to leave
a result of order $|\epsilon-1|$.

For this regime the rule now uses a smaller first step, a factor of
two between successive cuts and
$\mu-v=(1-\epsilon)/(\mu+v)$ to evaluate both Fresnel numerators.
The two near-air controls increase the independent contour orders from
28 and 36 to 112 and 160. The error limits are unchanged.

An extra check with $\epsilon=1+10^{-6}$ at $a=b=1$ exposed a
different problem. The first order-10 test with the finer grazing
grid still missed the field by 15.0%. A geometric cut nearly coincided
with the real branch. The square-root substitution then covered only
a sliver, leaving the preceding interval effectively singular.
Geometric cuts within one eighth of the branch position now give way
to the branch and its loss-dependent subdivisions.
The final relative field errors were 1.75e−9 for the weakly lossy case
and 2.90e−10 for its lossless counterpart.

## Geometry and clearance

A triangle has its vertical extrema at vertices. On a tube of radius
$r$, a surface line at fixed azimuth has tangent
$(1-r\boldsymbol\kappa\cdot n)t$ using the transported frame.
The prefactor is positive. Every such line therefore has its vertical
extrema at an end rim or a horizontal tangent. Test both projected
rims and the single possible interior turning point per arc panel.
Apply the same construction to $x,y$ for horizontal bounds. This handles
a bend dipping below both end rims and the flat end of a vertical tube
whose height is less than its radius.

## Integration

With the [earlier conventions](../../physics/earth/derivation.md), take
$\mu=\sin\theta$, $u=\cos\theta$ on the sky, with
$0<\theta<\pi/2$ and measure $\cos\theta\,d\theta$.
Continue with $\mu=-jx$, $u=\sqrt{1+x^2}$ on $x>0$. Reaction uses
$j\,dx$ there, transmitted power uses $dx$. Every azimuthal mean
contains exact opposite pairs, including when a ring must span multiple
batches. An integral never stores more than 256 directions per batch.

* **Fresnel transition.** For $v=\sqrt{\epsilon-1+\mu^2}$ take
  $\mathrm{Re}\,v\ge0$, $\mathrm{Im}\,v\le0$. Start near grazing at
  the scale $|\sqrt{\epsilon-1}/\epsilon|$, which can be small in
  seawater. On the evanescent axis also resolve the fastest vertical
  decay. Use geometric panels, splitting at the lower-medium branch in
  low loss and grading quadratically on either side. Small loss rounds
  the branch over the scale $|\mathrm{Im}\,\epsilon|/(2x)$.
* **Transmission.** With $y=v$ for TE and $y=v/\epsilon$ for TM,
  reflection is $(\mu-y)/(\mu+y)$ and the transmitted power weight
  is $4|\mu|\,\mathrm{Re}\,y/|\mu+y|^2$ for the corresponding
  [downward current transform](../../assembly/ground/README.md).
  The latter stays finite at the lossless branch. For a lossless
  dielectric, some waves evanescent in air can propagate below the plane.
  Their transmitted power remains part of the budget.
* **Extent.** Order $n$ uses $n$ Gauss nodes per radial interval.
  For horizontal extent $D$ and highest point $H$, the propagating
  phase derivative in elevation is bounded by $k\sqrt{D^2+4H^2}$.
  On the evanescent axis use $kD$ and update $D$ as height attenuation
  grows. Restrict phase advance to $0.75n$ per interval, half this
  next to a branch. Use at least $n+3+1.4kuD$ azimuths rounded up to
  an even count. The first three angular harmonics cover the dyad
  and one translation derivative. The rest resolve horizontal phase.
* **Tail.** With minimum metal height $h$, stop at $2khx=18+1.3n$.
  Include a lower probe height in place of one $h$ when present.
  The same exponent determines which panels can affect the horizontal
  sampling density at a given $x$. This keeps a high horizontal span
  from forcing thousands of rays where only a short feeder near the
  ground can contribute appreciably. The rule checks the total ray
  count before emitting the first batch. Its ceilings are 131,072
  propagating rays and 262,144 rays in all.

The sampling choices are numerical parameters. Height derivatives act
on the integrand with the nodes held fixed. Check convergence of slopes
as well as values. Very long, very low horizontal conductors can require
a different treatment such as the [image decomposition](../../assembly/ground/README.md).
The rule assumes positive air clearance and a passive lower medium with
$\mathrm{Re}\,\epsilon\ge1$.

## Reproduce

Run at the repository root. Replay uses the standard library.
Regeneration uses the normal package dependencies plus SciPy and
constructs only geometry for the doublet.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.field.spectrum.replay
python -m unittest tests.joint.test_spectrum
python -m experiments.field.spectrum.study --write
```

The [records](points.csv) use the [point dyad normalization](../../physics/earth/derivation.md).
Columns with prefixes `da_` and `db_` are derivatives with respect to
summed height and horizontal separation, both in air radians.
