# How far past a bend should the extra angular currents extend?

**Include some straight wire on both sides of the turn.** On a 2 mm elbow,
third order on the arc alone left a 122 µV difference from the unrestricted
solution on the eight passive loops. Extending it 5 mm down each straight
reduced that difference to 1.28 µV with 713 unknowns in place of 2,292.
On a 60° welded fan, moving the first restricted ring from 1.5 to 3 mm
reduced the main-arm current difference tenfold.

These are [research tests](../../../research/physics/bends.md) on specified
open conducting sheets. All numbers below come from [this study](study.py).
The comparison isolates the angular restriction by keeping the triangles,
drive and integration identical within each row group. The calculation still
assembles the full matrix. Coefficient counts alone do not predict runtime.

## Where first order fails

Use the [rounded elbow](../../bends/geometry.py) at 299.792458 MHz, 1 mm wire
radius and two 250 mm reaches. Apply 1 V peak along the continuous straight
span from $z=-50$ to $-25$ mm. The level-$q$ mesh has $4q$ equal bands
around the quarter turn, with inscribed 8- or 12-sided rings. Every passive
patch spans one half of the turn and one quadrant around the wire. Four
quadrants on each half sample both flanks. The loop column is the largest
$|\omega\Phi_B|$. The open column is the largest magnitude of the line
integral of the tangential field along any one of the 32 oriented patch sides.

[Elbow results](evidence/elbow.csv) at level 2 with 12 sides follow.
The local second harmonic extends to $z=-22$ and $x=22$ mm.
Port differences use $|Z-Z_{\rm full}|$ on the same mesh.

| Radius | Angular order | Unknowns | Port difference (mΩ) | Loop (µV) | Open (µV) |
| --- | --- | ---: | ---: | ---: | ---: |
| 2 mm | 0 | 191 | 212.04 | 3,929 | 82,144 |
| 2 mm | 1 | 573 | 4.784 | 886.5 | 7,067 |
| 2 mm | 1 + local 2 | 667 | 0.188 | 148.0 | 1,703 |
| 2 mm | 2 | 955 | 0.187 | 148.0 | 1,703 |
| 2 mm | Full | 2,292 | 0 | 86.2 | 1,934 |
| 4 mm | 1 | 573 | 1.639 | 871.8 | 3,622 |
| 4 mm | 1 + local 2 | 667 | 0.022 | 140.4 | 2,101 |
| 4 mm | Full | 2,292 | 0 | 106.6 | 2,136 |

At 2 mm with 8 sides the first-order loop maxima across levels 1, 2 and 3
are 948, 899 and 892 µV. Full results fall from 378 to 205 to 171 µV.
The restriction error persists through axial refinement. The 4 mm check
uses the same local rule without tuning. The [smooth tube](evidence/smooth.csv)
at level 2 puts first and third order 5.21 mΩ apart at 2 mm and 1.78 mΩ
apart at 4 mm. Absolute impedance still differs by 83 and 94 mΩ respectively
between that third-order tube and the unrestricted 12-sided sheets.
Their mid-turn cosine currents differ by 1.13% and 0.99% in complex amplitude.

### Moving the interface

The [width sweep](evidence/width.csv) adds the second and third harmonics
on the 2 mm arc and a margin on each straight. First order remains elsewhere.
The last column is $\max_p|V_p-V_{p,\rm full}|$ across the eight complex loop voltages.

| Margin | Unknowns | Port difference (mΩ) | Loop (µV) | Loop difference (µV) |
| ---: | ---: | ---: | ---: | ---: |
| 0 mm | 665 | 1.948 | 183.3 | 122.40 |
| 1.25 mm | 689 | 0.399 | 77.5 | 8.70 |
| 5 mm | 713 | 0.038 | 85.0 | 1.28 |
| 20 mm | 761 | 0.009 | 84.9 | 1.30 |

The lowest absolute loop residual occurs at 1.25 mm. It undershoots the
full result, as does the open trace at second order above. Cancellation
makes a single maximum a poor way to rank the approximations.

## A welded fan

The [specified seam](../../bends/facets.md#how-the-branches-meet) joins three
0.5 mm radius tubes at each end of a 20 mm bridge. Its central 10 mm carries
the 1 V drive. The horizontal and elevated arms extend 240 and 115 mm.
[The fan data](evidence/fan.csv) compare phasors at **fixed 3 mm cuts** on
all three right-hand branches. The first restricted ring moves on both joints.
Level 2 with 8 sides has 2,288 unrestricted unknowns.

| Angle | Order outside weld | First restricted ring | Unknowns | Main difference (µA) | Elevated difference (µA) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 60° | 0 | 3 mm | 769 | 9.260 | 0.709 |
| 60° | 1 | 1.5 mm | 1,023 | 0.1411 | 0.0284 |
| 60° | 1 | 3 mm | 1,203 | 0.0138 | 0.0020 |
| 60° | 2 | 3 mm | 1,637 | 0.00014 | 0.00002 |
| 75° | 1 | 1.5 mm | 1,023 | 0.0267 | 0.0069 |
| 75° | 1 | 3 mm | 1,203 | 0.00246 | 0.00050 |

At 60° the unrestricted outgoing currents are $8.9292-j5.9580$,
$0.6697+j0.6796$ and $-9.6174+j5.2072$ mA in main, elevated and bridge order.
Their sum has magnitude 73.61 µA. The integrated surface divergence inside
the cuts gives $Q=37.83-j9.82$ fC. With $e^{j\omega t}$ the identity
$\sum I=-j\omega Q$ holds to $5\times10^{-18}$ A over the table. This tests
orientation and accounting. The same edge flows enter both sides of the identity.
Absolute discretization matters more here. Refining the 60° eight-sided fan
from level 1 to 2 shifted the full impedance by about 0.53 Ω.

## How to check the experiment

[The projection](model.py) groups corresponding signed fluxes on transverse,
longitudinal and diagonal edges. Use an orthonormal real Fourier basis through
order $m$ on each group. The shared ring takes the lower adjacent order.
Interior weld edges keep individual coefficients. Solve $P^T A P u=P^T b$
and use $x=P u$ with the existing [triangle operator](../../bends/rwg.py).
[Thick-wire reduction](https://research.chalmers.se/en/publication/541355)
and [wideband stabilization](https://research.chalmers.se/en/publication/552684)
motivate checking solenoidal currents. A vertex stream function $y/a$ set
to zero on open rims produces a circulation through the weld by signed edge
differences. The first-order space reproduces it with per-triangle divergence
integrals below $2\times10^{-13}$ for unit amplitude. This construction
alone cannot establish low-frequency stability.

[The contour probe](flux.py) uses the [PEC condition](https://arxiv.org/pdf/1909.11772#page=4)
and Faraday's law. For $G=e^{-jkR}/R$ let $U=\int GJ\,dS$ and
$D=\int G\,\nabla_s\!\cdot J\,dS$. The passive path voltage is

$$
-\frac{j\eta}{4\pi}\left[k\int_a^b U\cdot d\ell+
\frac{D(b)-D(a)}{k}\right].
$$

On a closed loop only the first term remains. For the singular part,
project the observer into the source plane and let $d$ be its absolute height.
With in-plane displacement $r$ from the projection, the identities
$\nabla_s\cdot[r/(R+d)]=1/R$ and $\nabla_s R=r/R$ reduce both moments to
edge primitives. The dynamic remainder uses a collapsed-square Gauss rule.
Increasing the line and source orders from (6, 2) to (10, 4) moves every
loop by less than 0.018 µV and every open trace by less than 0.16 µV.
Increasing matrix orders from (10, 5) to (16, 6) on the level-2 octagonal
2 mm control moves the maxima by less than 0.006 and 0.17 µV. A separate
sphere integral agrees with accepted power to $1.4\times10^{-11}$ relative
on the triangular cases. Global power balance cannot diagnose the local defect.

[Radius sensitivity](evidence/sensitivity.csv) uses fixed connectivity and
projection. Reciprocity gives $Z'=Z^2(x^T A'x-2b'^T x)$ with ordinary
transposes. Centered differences of the operator use steps 0.05 and 0.025 mm.
The finer estimate differs from directly differencing the re-solved ports by
at most $1.6\times10^{-6}$ Ω/mm. At level 2, 8 sides and 2 mm the full slope
is $-0.00679-j0.10940$ Ω/mm. Its complex difference from first order is
2.92 mΩ/mm, falling to 0.194 mΩ/mm with local second order. The level-1
full slope differs by 7.48 mΩ/mm. Mesh sensitivity still exceeds both.

Run from the checkout with NumPy, SciPy and a C++17 compiler with OpenMP.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.bends.test_study
python -m experiments.physics.bends.study /tmp/bend-results
```

Use `--group elbow`, `width`, `smooth`, `fan` or `sensitivity` to replay one
table. The [tests](test_study.py) include a singular triangular source with
an independent radial integral and a fresh small elbow solve. Before using
a fixed margin as a design rule, vary side count and diagonal orientation,
scan [displaced power boxes](../../bends/transition.md), and test other
weld shapes. A rounded solder joint would change the metal.
