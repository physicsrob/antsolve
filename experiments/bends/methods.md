# A surface reference for a round wire

The [comparisons](README.md) keep the physical surface, excitation, current definition and measurement directions fixed when adding angular resolution. This controls one modeling assumption. The [triangular control](triangles.md) changes the surface discretization, basis and integration together. The [wire controls](wire.md) also change the kernel and end condition. Treat agreement on a *change* and convergence to an *absolute value* as separate claims.

## Reproduce the study

Run from a checkout. The reduced-wire calculations use the project's NumPy and CPU PyTorch environment. The surface experiments use NumPy, SciPy and a C++17 compiler with OpenMP. The figure additionally needs Matplotlib. On Linux, the first assembly in each process compiles a temporary shared library with `g++` or the compiler named in `CXX`. The reference runs used GCC 13.3, Python 3.12.3 with NumPy 2.5.5 and PyTorch 2.13.0+cpu, and Python 3.13.12 with NumPy 2.5.0 and SciPy 1.18.0. Matplotlib was 3.11.0. The production package acquires no dependencies.

~~~sh
export PY=.venv/bin/python SCI=.venv-scipy/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
make test-bends
out=$(mktemp -d)
THREADS=2 JOBS=2 bash experiments/bends/replay.sh "$out"
ANTSOLVE_BEND_RESULTS="$out" make test-bends
"$SCI" -m experiments.bends.figure --data "$out" "$out/bends.png"
"$SCI" -m experiments.bends.shapes "$out/shapes.png"
~~~

Set both Python variables to the same interpreter if it has all dependencies. `make test-bends` includes live solves and checks the archived tables by default. With `ANTSOLVE_BEND_RESULTS` it checks regenerated tables. The [replay](replay.sh) accepts an optional group name after the output directory. Only the full replay produces every input for the second test command. The wire and smooth surface groups use up to `JOBS` processes. `THREADS` caps OpenMP teams in the replay. The boundary and infinite-line controls request up to two threads. Set both to 1 to minimize concurrency. Dense matrices still require several GiB for the largest cases. The largest fixed-face control has 14,088 edge coefficients and one full complex matrix alone occupies about 3 GiB. Use the example below to try the calculation without the full replay.

~~~sh
"$SCI" - <<'PY'
from experiments.bends import fields, geometry, surface
pairs = surface.integrate(geometry.bend(level=2, radius=0.010), m=2)
for m in (0, 1, 2):
    sol = surface.solve(pairs, m)
    _, (inside, outside) = fields.turn(sol)
    print(m, sol.z, abs(inside / outside))
PY
~~~

The last row gives about $47.32272+j15.41366$ Ω and an inside/outside ratio of 1.750. These modules serve the fixtures in this study. Arbitrary swept surfaces can intersect or defeat the close-pair integration rules. These functions perform no general intersection or topology checks.

## Geometry and drive

The [paths](geometry.py) consist of straight sections and tangent circular arcs. A perfect conductor is modeled as an open sheet of radius $a=1$ mm in free space. The only closure is the [torus control](loop.md). The rims of the open tubes have zero normal surface current. The study uses peak phasors with $e^{j\omega t}$, $\eta=376.73$ Ω and $k=6.283185308 f/(299.8\times10^6)$ rad/m, retaining the constants of the [straight controls](../galerkin/methods.md).

* **Compact bend.** Retain the tips of [bend.nec](../../benchmarks/models/bend.nec) at $(0,0,-0.25)$ and $(0.25,0,0)$ m and its 299.792458 MHz frequency. A quarter circle joins the incoming $+z$ and outgoing $+x$ spans. Drive $+z$ from −50 to −25 mm. Moving this one original interval back from the corner keeps the whole source straight as the radius changes.
* **Doublet.** At 7.1 MHz follow the wire from $(-10,-0.025,15)$ m along $+x$, down the first feeder at $x=0$, across in $+y$ at $z=1$, up the second feeder, then along $+x$ to $(10,0.025,15)$ m. The arms end on different conductors at the top. Each ends in a 10 mm radius turn onto the line. The bottom 5 mm radius bends leave a 40 mm straight drive between them. The [reserved case](protocol.md#before-running-the-reserved-case) changes spacing to 75 mm, upper radius to 7.5 mm and straight drive to 65 mm.
* **Resolution.** The level $q$ multiplies axial counts throughout, including $3q$ per arc and $4q$ on the drive. There are $31q$ and $98q$ panels on the two shapes respectively, with cubic grading toward the tips. `arcs` doubles the arc counts alone. `move` halves the nearest straight interval on each side of the upper turns, giving the rest to its neighbor at fixed count. The separate [arm redistribution](transition.md) moves cuts farther out.

The tangential impressed field on a straight driven span of length $L$ is $1/L$ V/m, for 1 V peak. Metal is continuous through the source. With $I_0$ the total axial current, $Y=L^{-1}\int_{\rm drive} I_0(s)\,ds$ for this drive. Thus $Z=1/Y$ and accepted power is $\operatorname{Re}(Y)/2$. The ring control distributes a unit loop voltage using the metric described in its [derivation](loop.md).

## Surface equation

Transport a transverse orthonormal frame $\mathbf e_1,\mathbf e_2$ without twist along the centerline $\mathbf C(s)$ parameterized by arclength $s$. Use tangent $\mathbf t=\mathbf C'$, curvature $\boldsymbol\kappa=\mathbf t'$, radial unit vector $\mathbf r=\mathbf e_1\cos\phi+\mathbf e_2\sin\phi$ and $\mathbf w=\partial_\phi\mathbf r$. The sheet is $\mathbf x=\mathbf C+a\mathbf r$, with $h=1-a\boldsymbol\kappa\cdot\mathbf r>0$ and $dS=a h\,ds\,d\phi$.

Represent axial current by $I$ in amperes, so $I\,d\phi/(2\pi)$ crosses a cut ring. The hoop coefficient $H$ is in A/m and differs from the magnetic field. The useful quantities are

$$
\begin{aligned}
\mathbf J\,dS &= (h\mathbf t I+a\mathbf w H)\,ds\,d\phi/(2\pi),\\
(\nabla_S\cdot\mathbf J)\,dS &= (\partial_s I+\partial_\phi H)\,ds\,d\phi/(2\pi).
\end{aligned}
$$

For the outgoing Green function $G=e^{-jkR}/(4\pi R)$, the tested electric-field integral equation is

$$
\frac{j\eta}{k}\iint_{S\times S}
\left(k^2\mathbf J_i(\mathbf x)\cdot\mathbf J(\mathbf y)
- (\nabla_S\cdot\mathbf J_i)(\mathbf x)(\nabla_S\cdot\mathbf J)(\mathbf y)\right)G
\,dS_{\mathbf y}\,dS_{\mathbf x}
=\int_S\mathbf J_i\cdot\mathbf E_{\rm drive}\,dS .
$$

The [trial and test spaces](surface.py) use real Fourier functions through $m$ with complex coefficients. Endpoint values of $I$ are shared across panels. The mean is linear for `degree=1`. For `degree=2` it gains a local $4u(1-u)B$ term in panel fraction $u$. Its contribution to the mean over the panel is $2B/3$. Nonzero axial harmonics remain linear. $H$ is constant along each panel in all of its angular modes.

At order 0 keep only the axial mean. At positive orders include the mean hoop coefficient and both sine and cosine for each component. To separate divergence-free degrees of freedom from charge, choose $(\partial_s I+\partial_\phi H)/k$ as independent coefficients for nonzero harmonics. Reconstruct the corresponding hoop current by integrating in angle. The axial mean determines its own divergence. This change of coordinates leaves the represented currents unchanged.

The complex symmetric matrix is assembled in double precision. Symmetric diagonal scaling uses the inverse square root of the largest absolute entry in each row. SciPy solves the scaled system. The residual uses the original full matrix. The [regional calculation](sensitivity.md#restricting-the-solution) removes columns that would create angular current outside the selected panels, then solves in that smaller space.

## Integration and radiation

[The C++ integrator](integrals.cpp) stores one triangle of panel pairs. For $p=2m+1$ each pair stores $(3p+1)^2$ vector entries and $(p+1)^2$ scalar entries before enforcing continuity. A single assembly supplies all lower angular orders at that resolution.

* Parallel spans in either orientation and points on one circular section reduce to an integral over signed separation. Integrate the overlap moments of the two axial polynomials analytically, including fourth degree for two quadratic terms. Split at overlap breakpoints and zero. Quartic grading resolves the integrable logarithm as separation vanishes.
* On a common straight axis, the angular convolution is diagonal in harmonic order. For nearby rings with center separation $d$, integrate the relative angle using $\delta=(d/a)\sinh u$ and both signs. On curved sections also integrate the angle of one point around its ring. Separated rings use periodic trapezoidal rules. Metric and tangent factors need one additional harmonic.
* For distinct sections, shorten the longer interval recursively when needed. At a shared rim split the square into triangles and use a squared radial coordinate. The nominal axial Gauss order is 8, with 6 extra points on the transformed singular intervals. A check increases the base order to 12. The specialized pair rules assume the matching frames, constant radius and section labels of these fixtures.

[Far fields](fields.py) integrate $\mathbf J\,e^{jk\mathbf n\cdot\mathbf x}$ directly. Project onto $\hat\theta,\hat\phi$ and multiply by $-j\eta k/(4\pi)$ for the two $r e^{jkr}\mathbf E$ phasors in volts. Sample seven Gauss points per panel and $m+10$ periodic angles. Integrate radiation over 12 Gauss points in $\cos\theta$ and 24 azimuths. The [denser rule](evidence/sphere.csv) doubles all four counts. The two recorded directions are $(90°,90°)$ and $(45°,0°)$ in $(\theta,\phi)$ for the bend and doublet. The individual straight dipole uses $(90°,0°)$ for the first.

`pattern_rel` is the sphere-weighted $L^2$ norm of the complex **difference** divided by the reference norm, keeping phase, both components and the original drive strength. `peak_rel` divides the maximum pointwise vector difference by the largest reference amplitude. In [surface.csv](evidence/surface.csv) and [reserved_surface.csv](evidence/reserved_surface.csv) the reference is the highest $m$ on that same grid with a quadratic mean. A zero on the reference row is automatic. [patterns.csv](evidence/patterns.csv) instead uses fixed order-2 comparisons with level 12 for the bend and level 4 for the doublet. `defect_pp` is $100(P_{\rm rad}/P_{\rm in}-1)$ in percentage points.

## Checks on the operator

* On [eight straight grids](evidence/straight.csv), including a parallel pair, the linear uniform solution agrees with the previous [piecewise linear implementation](../galerkin/evidence/graded.csv) within $1.2\times10^{-7}$ Ω. With 128 panels per outer span, 12 over the drive and a quadratic mean, the differences to the [independent spectral dipole](../galerkin/reference.md) and [pair](../galerkin/pair_reference.md) are 0.00239 and 0.00209 Ω. Both spectral references impose an angularly uniform axial current. In the 10 mm spaced pair at 96 panels per outer span, admitting angular order 2 moves impedance from 0.30768 + j9.29631 to 0.29629 + j9.13019 Ω.
* Across [54 torus comparisons](evidence/torus.csv) with the [independent ring calculation](loop.md), the largest difference at matching angular order is $5.64\times10^{-8}$ Ω. The first three axial cosine coefficient differences are below $4.83\times10^{-9}$ of the reference mean. Matching a truncated solution is distinct from converging in angular order.
* [Direct integration tests](test_pairs.py) check separated, coincident and joining panels. Arbitrary currents test the divergence map and radiation identity without a solve. The [triangle tests](test_rwg.py) repeat these checks with a different discretization. The [local flux test](local.md#direct-check-on-a-known-current) integrates the Poynting vector directly for prescribed currents with a nonzero boundary term.
* Across the primary and reserved tables the largest relative equation residual is below $2.4\times10^{-11}$. The largest global power discrepancy is below $10^{-11}$ percentage points. Both can be small on an inaccurate mesh. Interpret them alongside the [local power](local.md) and [electric boundary](boundary.md) checks.

## How stable are the numbers?

For $m=2$ compare the absolute impedance and the shift from $m=0$ using the same panel pairs. The quadratic mean is used throughout this table.

| Nominal shape | Level | $Z_2$ (Ω) | $Z_2-Z_0$ (Ω) |
| --- | ---: | ---: | ---: |
| Bend | 2 | 47.322716 + j15.413658 | −0.005850 − j0.132450 |
| Bend | 4 | 47.325248 + j15.428266 | −0.005850 − j0.132488 |
| Bend | 8 | 47.325576 + j15.430127 | −0.005850 − j0.132493 |
| Bend | 12 | 47.325610 + j15.430314 | −0.005850 − j0.132493 |
| Doublet | 2 | 357.792973 − j932.737363 | −0.012474 + j0.099755 |
| Doublet | 3 | 357.779327 − j932.709305 | −0.012595 + j0.099869 |
| Doublet | 4 | 357.775706 − j932.701899 | −0.012639 + j0.099911 |

The angular correction moves by 0.000061 Ω on the last two doublet grids, compared with 0.00825 Ω for the absolute impedance. Continuing to level 6 with order 1 gives 357.77375 − j932.69788 Ω. At level 4, moving cuts next to the elbows changes the nominal impedances by less than $10^{-6}$ Ω. Doubling only arc counts changes them by less than $1.5\times10^{-5}$ Ω, measured at order 2 for the compact bend and order 1 for the doublet. The order 8 to 12 integration check at level 2 changes the tested impedances by less than $7\times10^{-7}$ Ω. These are observed spreads. None is a rigorous error bound.

The largest sensitivity to axial resolution came from the long wires. From level 2 to 4 the uniform doublet changes by **4.784 Ω** with a piecewise linear mean and **0.0392 Ω** with the quadratic mean. This motivated the separate enrichment. At the 2 mm radius compact bend, increasing angular order at level 4 changes the [inside/outside magnitude ratio](evidence/turns.csv) from 4.061 at order 1 to 3.365, 3.707, 3.669 and 3.691 at orders 2, 3, 4 and 6. Its convergence is nonmonotone.

### Comparison with reduced wires

At the [refined wire setting](wire.md#radius-sweep-for-the-surface-comparison) with $q=8$, the complex field difference from the fixed surface comparison is 3.714% on the compact bend and 0.00323% on the doublet. In the latter, the small field difference coexists with a noticeable local flux discrepancy. At a 0.50 m upper half-side, the [wire flux](evidence/wire_flux.csv) is +62.077 µW for coarse center testing and +6.692 µW for Galerkin on the same mesh. The refined level-4 wire gives −0.674 µW for Galerkin. The [sheet](evidence/flux.csv) at level 4, order 2 gives −0.00757 µW. The filament integration excludes disks of nominal wire radius where the wire exits. The sheet integration includes the hollow interior and uses the field on the actual surface. These are different measurement domains. Do not read their ratio as an accuracy improvement factor.

## Table guide

The last argument to [replay.sh](replay.sh) selects a group. The [evidence directory](evidence/) has 34 CSV tables with 4,137 data rows, excluding headers. Most numerical columns carry units in the header. The transient `patterns.npz` file transfers complex fields between environments and stays in the replay directory. A same-machine byte comparison can detect changes in the saved values. On different numerical libraries, use the tests and the resolution studies to judge differences.

| Group | Generated tables and interpretation |
| --- | --- |
| `wires` | [wire](evidence/wire.csv), [wire_slopes](evidence/wire_slopes.csv), [wire_flux](evidence/wire_flux.csv) and [fan_wire](evidence/fan_wire.csv) compare center and integrated testing. |
| `sheets` | [surface](evidence/surface.csv), [turns](evidence/turns.csv), [flux](evidence/flux.csv), [sphere](evidence/sphere.csv), [slopes](evidence/slopes.csv) and [patterns](evidence/patterns.csv) vary one resolution at a time. [reserved_surface](evidence/reserved_surface.csv), [reserved_turns](evidence/reserved_turns.csv) and [reserved_flux](evidence/reserved_flux.csv) use the 75 mm spacing. |
| `reference` | [straight](evidence/straight.csv), [loop](evidence/loop.csv), [torus](evidence/torus.csv) and [tem](evidence/tem.csv) test controlled limits. [regions](evidence/regions.csv), [derivatives](evidence/derivatives.csv) and [common](evidence/common.csv) test restrictions, gradients and arm exchange. |
| `power` | [scan](evidence/scan.csv), [transition](evidence/transition.csv) and [transition_cuts](evidence/transition_cuts.csv) move measurement boundaries and straight-arm cuts. |
| `boundary` | [boundary](evidence/boundary.csv) and [boundary_jumps](evidence/boundary_jumps.csv) probe the total tangential field and surface charge jumps. |
| `triangles` | [rwg_straight](evidence/rwg_straight.csv), [rwg_bend](evidence/rwg_bend.csv), [rwg_fan](evidence/rwg_fan.csv) and [sectors](evidence/sectors.csv) use triangular elements. [profiles](evidence/profiles.csv) samples the smooth sheet for comparison. |
| `ladder` | [rwg_line](evidence/rwg_line.csv) tests a fully triangulated feeder, symmetric and asymmetric. |
| `radius` | [radius](evidence/radius.csv) varies the smooth or polygonal radius using independent static predictions. Uses the output directory's `rwg_line.csv` if available, otherwise the archived one. |
| `strips` | [strips](evidence/strips.csv) subdivides a fixed octagon. [strip_integration](evidence/strip_integration.csv) increases quadrature on the coarser axial grid. |
