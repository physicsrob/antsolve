# Comparison protocol and methods for the insulated doublet

## Test fixed before the line and surface profiles

Use the [7.1 MHz jacketed copper doublet](../../../docs/insulated-doublet.md)
and its existing two meshes. The earlier calculation included a
[current at 8 m](../../../experiments/sleeve/volume/copper.md).
Both its wall methods used the same model of the conductor and
insulation. We want an additional calculation in which those
assumptions can change. Retain the earlier geometry and physical
constants. The second installation changes only one parameter. Reduce
the left arm reach by 1 m and increase the right by 1 m so they project
9 m and 11 m from the verticals. A 1 V peak differential drive acts
uniformly along the bottom 40 mm span.

With each antenna over the same soil, solve before and after adding
the wall. At 25 equally spaced cuts from z = 2 to 14 m inclusive,
read the **metal** currents on both verticals, counting upward.
Form the common current per wire C and differential current D from
their half-sum and half-difference, taking the +y leg first. Subtract
complex values across states on each method's own mesh to get the
wall effect ΔC. Compare the 25 complex entries as vectors. Use the
Euclidean norm of the difference divided by the norm of the reference
profile. This is a discrete set of samples. Do not interpret its RMS
as the continuous integral along the whole line.

* **Two methods.** Compare Antsolve's public tube and triangular wall
  solve with a separate calculation using a centreline current, static
  charge correction for insulation, a volume wall and independently
  integrated ground reflection. Compare C and D with the wall present
  and absent, and ΔC directly, using the finer line calculation as
  denominator. Use 2% as a practical comparison target for common
  current, 0.5% for differential, and 1% and 0.5% respectively for
  changes under mesh refinement within each method. The zero C control
  instead needs maximum magnitude below 0.1 nA. The targets are for
  these fixtures. A missed comparison should be retained.
* **Numerical controls.** Compare the guide and refined surface meshes.
  In the other method vary line discretization and wall cell size.
  Check accepted work against radiation, soil, copper, insulation and
  wall contributions to 0.1%. Require nonnegative dissipation. Estimate
  the fictitious wall response on the equal-arm guide case by giving
  the wall the permittivity of air. Rotate the unequal-arm guide case
  180 degrees about z and reverse excitation polarity to keep the drive
  along +y. This must preserve D and reverse C. Require less than
  0.1 nA maximum absolute discrepancy in the two profiles.
* **Drive control.** Excite just the inner 20 mm of the 40 mm bridge
  in the equal-arm installation, on the guide mesh. Keep all bends,
  metal and plastic in place. Compare C and ΔC directly. This tests one
  idealized drive parameter. No connector or tuner is present.

No measured values for the insulated installation are available.
This study cannot calibrate on-site current or quantify the accuracy
of a physical current clamp.

## Geometry and methods

A copper wire with radius 1 mm and conductivity 58 MS/m follows
each half of the doublet. One continuous 1.5 mm outer radius jacket
with relative permittivity $2.3-j0.01$ covers both legs, both arms
and the bottom bridge. The arms run along x at z = 15 m. The
verticals lie at x = 0, y = ±25 mm. The 10 mm top and 5 mm bottom
bend radii refer to the centreline. The bridge runs along y at
z = 1 m. Both methods count +1 V along +y. The soil below z = 0
has relative permittivity 13 and conductivity 0.005 S/m. The
1.20 × 0.15 × 2.40 m panel centred at (0, 0.301, 2.5) m has relative
permittivity $4-j0.2$. Its nearest face is 199.5 mm from the jacket.

1. [Antsolve](site_run.py) uses circular tubes with continuous bends,
   axial and circumferential currents through angular order one,
   [projected jacket polarization](../../../experiments/sleeve/README.md),
   the surface of the panel and a spectral ground reflection.
   Refine from 98 to 196 tube panels, from 8 × 1 × 16 to 10 × 1 × 20
   divisions on the graded wall faces and from 8/6 to 10/7 for self
   and mutual integration. Keep the ground order at 10.
2. The [line calculation](line.py) has a continuous piecewise
   linear current on straight centreline segments with zero
   current at the free ends. Refine from 179 to 315 unknowns on
   the equal arms, from 3 to 6 chords per bend and from about
   400 to 200 mm between nodes on long runs, with shorter segments
   at their ends. [Wall coupling](line_wall.py) uses the field
   of point current elements, a [volume calculation](../../../experiments/field/slab/method.md)
   with cubic cells, and a [spatial Sommerfeld integral](../../../experiments/field/reference/method.md).
   Change the volume grid independently from 48 × 6 × 96 to
   64 × 8 × 128 cells. Also raise line quadrature from 6 to 10,
   reflected-field source quadrature from 2 to 3, direct wall
   illumination from 8 to 12 and wall interpolation from 10 × 5 × 8
   to 12 × 6 × 10 per tile on the equal arms.

### How the second calculation represents insulation

With time factor $e^{j\omega t}$, let $s$ be arc length, $u,v$ be
current basis functions, $\mathbf t$ the local unit tangent and $R$
the separation between two points on the centreline. With the
$1/(4\pi)$ factor outside the kernel, define

$$
G_a^0=(R^2+a^2)^{-1/2},\qquad
G=G_a^0+\frac{e^{-jkR}-1}{R},\qquad
Q=(1-1/\epsilon_r)(G_b^0-G_a^0).
$$

Here $a$ is metal radius and $b$ is jacket radius. The electric
field integral equation, tested against the same piecewise linear
functions, gives this impedance before adding ground and wall.

$$
Z_{uv}=\frac{j\eta}{4\pi k}
\iint \left[k^2 u(s)v(s')\,\mathbf t(s)\cdot\mathbf t(s')\,G
-u'(s)v'(s')(G+Q)\right]ds\,ds'
+ Z_i\int u(s)v(s)\,ds.
$$

The static source integrals use elementary antiderivatives.
Only the charge term gets $Q$. For uniform charge density $q$ on
an infinitely long straight wire, integrating $G_b^0-G_a^0$ over
the entire axis gives $-2\log(b/a)$. The correction to the
potential at the conductor is therefore
$q(1/\epsilon_r-1)\log(b/a)/(2\pi\epsilon_0)$, exactly the
electrostatic change from filling the annulus. Using this kernel
for varying charge is an approximation. It omits the radiating
polarization of the coating and its angular structure. The
[focused checks](test_line.py) test the differential long-line
limit against the [infinite-pair mode](../../../experiments/sleeve/line/modes.csv),
verify static integrals against direct numerical quadrature and
check the electric field dyad against a charge integral.

For example, with perfect conductors spaced $d$ apart, integrating
the difference between the two softened kernels gives
$L_a=\log(\sqrt{d^2+a^2}/a)$ per leg after taking out the common
factor of two. The charge contribution becomes
$L_q=L_a+(1-1/\epsilon_r)(L_b-L_a)$. In the differential quasi-TEM
limit, $Z_c=(\eta/\pi)\sqrt{L_a L_q}$ and
$\beta=k\sqrt{L_a/L_q}$. The real parts are 455.20 Ω and 0.153358
rad/m, versus 455.10 Ω and 0.153367 rad/m in the transverse Maxwell
calculation. This tests the leading uniform-line approximation.
The finite antenna calculation uses the integral equation above.

The internal impedance per metre is
$Z_i=\gamma I_0(\gamma a)/(2\pi a\sigma I_1(\gamma a))$, with
$\gamma^2=j\omega\mu_0\sigma$ and $I_n$ modified Bessel functions.
Both calculations use circular-conductor skin theory. Both use
the same ideal material data, half-space model, electric drive
and nominal geometry. The independent calculation reuses earlier
research code for the volume panel, ground interaction and power
integrals. It replaces the wire, insulation and direct field
calculations that the earlier comparison shared.

### An additional reciprocity check

On the narrowed drive and rotated cases, add a second distributed
test field along +z between 6.74 and 9.26 m, half a volt on each
leg. Contracting this field with the metal current and dividing by
the test voltage gives the spatial average of C.
Each panel is quadratic, so a two-point Gauss integral on each
side of the central seam gives that average exactly. The offline
replay independently reconstructs the same integral from the five
stored cuts at 7, 7.5, 8, 8.5 and 9 m. Drive the second field
alone and compare the response at the bridge to that average
with the bridge driven alone. Reciprocity requires equality of
the complex transfer admittances. A shared error in both transfer
directions could still pass.

### Additional check at the panel edges

The first equal-arm profiles disagreed by 0.1195% over the 25 cuts,
but by 2.44% at z = 4 m, 300 mm above the top edge. At that cut the
guide and refined surface results differed by 3.90%. The absolute
difference between the refined surface and line models was 8.1 nA/V.
At z = 2.5 m on the unequal arms, the guide model and the alternate
line differed by 4.75% on ΔC. The panel is only 200 mm from the wire,
while the central straight panels are 1260 or 630 mm long.

To separate axial resolution from wall resolution, repeat the
calculation with [extra cuts](edge.py) in just the two long straights.
Keep the guide surface model, its 40 mm drive and its wall. Split
the first two 1.26 m panels on each vertical above z = 1.7 m into
eight apiece. Split the next two into four and two respectively.
This makes 134 panels on the entire antenna. Independently split
the full-size segments of the 315-unknown line into four for centres
below z = 4.5 m and two from there to 5.5 m. Keep the finer volume
panel. Solve every case again without the wall on the same mesh.

Report ΔC vector changes and the worst pointwise differences
at the original 25 heights. The local comparison is a diagnostic
chosen after seeing the first profiles. Keep the original scores.

## Replay and regenerate

The [current profiles](profiles.csv) store the complex metal currents
in amperes in columns `plus_i_A` and `minus_i_A`, with i from 0 through
24 and height $z=2+i/2$ in metres. Each row includes the input
impedance, accepted and outgoing powers in watts, and the linear
residual. [Transfer readings](transfer.csv) retain both drive
directions and the separate integral from the measured cuts.

Replay the comparisons using only the standard library.

```sh
python -S -m research.validation.ladder.site_check
python -S -m unittest research.validation.ladder.test_site
```

For new calculations use the source checkout with NumPy, SciPy,
PyTorch and a C++17 compiler. Choose a fresh directory each time.
The commands skip completed states so an interrupted run can resume
on the same revision. They write one checkpoint per solved state.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest research.validation.ladder.test_line research.validation.ladder.test_edge
for case in guide_equal guide_offset fine_equal fine_offset short_equal mirror_offset edge_equal edge_offset
do
    python -m research.validation.ladder.site_run "$out/run" "$case" || break
done
python -m research.validation.ladder.line_wall "$out/run"
python -m research.validation.ladder.line_wall "$out/run" --offset
python -S -m research.validation.ladder.site_check --from-directory "$out/run" --out "$out"
```
