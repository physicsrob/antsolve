# How much does a telescoping shoulder change the cut?

**Keep Antsolve for tuning these dipoles.** Against a resolved, axisymmetric
metal surface, its largest errors across five shapes and two wire meshes
were **0.324% in complex impedance** and **0.0333% in resonance**. Both
meet the [design targets](../../../research/physics/diameter-steps.md) of
1% and 0.2%. The electric field near the step needs separate treatment.

At fixed frequency, move both open tips equally until the input reactance
vanishes. Keep the feed, shoulders and radii fixed. A positive
[extension](tips.csv) lengthens **each** tip. On the high taper, Antsolve
calls for about **1.03 mm more metal per tip** than the surface calculation.

| Shape | Target MHz | Resolved mm | Antsolve 3× mm | Tied mm | Bridge mm |
|---|---:|---:|---:|---:|---:|
| Step 14 | 300 | −9.145 | −9.115 | −9.127 | −9.144 |
| Step 19 | 300 | −11.677 | −11.616 | −11.670 | −11.671 |
| High taper | 14.175 | +69.15 | +70.18 | +70.69 | +68.99 |

Refining the surface moved those cuts by 0.004, 0.003 and 0.126 mm.
These are numerical sensitivities on ideal conductors. Clamps, finite
walls, internal overlaps, losses, nearby elements and feed hardware are
outside this calculation. No production solver changed.

## What carries the current?

The [single-step control](../../solvers/validation/step.py) is a 0.5 m
open tube in free space. The radius drops from 2 to 1 mm after 14 of 21
equal intervals, 83.33 mm right of center. The other positions, 11 at
the drive edge and 19 toward the tip, test the same method without
retuning it. The last two cases use [W4RNL's dimensions](https://antenna2.github.io/cebik/content/amod/amod82.html)
from the [repository transcription](../../../compatibility/validation/protocol.py)
with PEC throughout. In every case a uniform 1 V peak drive covers the
original central interval of intact metal. Its width stays at 23.810 mm,
281.354 mm or 203.200 mm for the steps, low taper or high taper respectively.
The port current is its spatial average. Antsolve 3× triples the original
cuts with its ordinary rim refinement. All ten stock impedances agree
with the [archived wide-port runs](../../solvers/default/evidence/steps.csv)
to within 0.000001 Ω.

Three [Galerkin solutions](surface.py) share the same axial mesh, full
phase and angular integrals. Their differences separate two effects.

* **Shell** lets total current vary continuously along the cylinders and
  across each radial annulus. Its derivative supplies the charge.
* **Bridge** ties all annular nodes to one value. The radial surface current
  is then $\pm I/(2\pi r)$ with zero annular charge. It adds no unknowns
  to the tied wire system.
* **Tied** also removes the radial vector-potential term. Both cylinder
  ends share one current without artificial endpoint charges, following
  the approximation in [Butler et al., §III](https://summa.unm.edu/notes/In/0238.pdf#page=47).
  Antsolve uses a different [wire basis](../../../antsolve/solvers/sinusoidal.py)
  and [kernel correction](../../../antsolve/solvers/integrals/cylinder.py).

The table compares [nominal impedances and rising half-wave zeros](comparison.csv).
Errors use the magnitude of the complex difference from the finer shell
solution. The frequency offset is Antsolve 3× relative to that solution.

| Shape | Shell Ω | Zero MHz | Antsolve 3× Δf | Antsolve 3× error Ω | Tied error Ω | Bridge error Ω |
|---|---:|---:|---:|---:|---:|---:|
| Step 14 | 84.275 + j30.645 | 289.002 | +0.0117% | 0.091 | 0.066 | 0.0033 |
| Step 11 | 86.853 + j47.063 | 284.033 | +0.0066% | 0.054 | 0.080 | 0.0040 |
| Step 19 | 83.537 + j34.993 | 286.946 | +0.0230% | 0.188 | 0.023 | 0.0155 |
| Low taper | 75.797 + j9.291 | 14.0466 | +0.0021% | 0.021 | 0.007 | 0.0010 |
| High taper | 72.123 − j13.844 | 14.3643 | +0.0201% | 0.238 | 0.314 | 0.0310 |

Carrying constant radial current improves the tied model in all five
cases. On the high taper that term adds **+j0.342 Ω**. Releasing the
charge constraint then contributes **−j0.0275 Ω**. At step 19 the charge
term matters more, accounting for +j0.0150 of the +j0.0224 Ω shift.
These are paired differences. The change in either difference under
mesh refinement was below 0.0001 Ω, even when absolute impedance moved
by 0.038 Ω. Applying these shifts directly to Antsolve would mix models.

## Fields and design derivatives

At the step plane the [electric-field error](fields.csv) is
$\|\mathbf E-\mathbf E_{shell}\|_2/\|\mathbf E_{shell}\|_2$ for the same
1 V drive. Each entry below gives **4 mm / 10 mm** from the axis.
[Grading](../../../antsolve/solvers/ends.py) adds five dyadic knots on each
side of a step. Ring projection spreads the **same** sinusoidal current
and charge over the tube circumference. The ordinary
[line calculation](../../../antsolve/kernels/exterior.py) is checked by
collapsing those rings to the axis.

| Shape | Antsolve 3× | Rings only | Grading only | Grading + rings |
|---|---:|---:|---:|---:|
| Step 14 | 10.84 / 1.68% | 8.86 / 1.47% | 4.95 / 0.54% | 1.19 / 0.17% |
| Step 11 | 16.55 / 3.35% | 13.36 / 2.55% | 8.37 / 1.51% | 2.08 / 0.50% |
| Step 19 | 10.85 / 1.66% | 8.91 / 1.47% | 5.04 / 0.60% | 1.28 / 0.21% |

The shell field changed by less than 0.06% on refinement. At step 14,
4 mm out, the axial component alone misses by 40.3% with Antsolve 3×
and 3.1% with both changes. The corresponding azimuthal magnetic
errors are 0.156% and 0.061%. Test this combination next for exterior
fields, including closer probes. Extra cuts alone increased the high
taper impedance error from 0.238 to 0.309 Ω.

For step 14 the [fixed-mesh slopes](slopes.csv) are in Ω/mm. Increasing
the left radius gives −0.811 − j13.608 in the shell and −0.809 − j13.741
by Antsolve 3× autograd. Moving the shoulder right gives −0.04709 − j0.14838
and −0.04726 − j0.14899. The relative differences are 0.98% and 0.41%.
Halving the centered steps to 0.005 and 0.25 mm changes each shell
slope by less than 0.001% on the coarser mesh. At equal radii the
one-sided shell reactance slopes approach one another. Halving the radius
increment from 0.010 to 0.005 mm narrows their spread from 0.307 to
0.153 Ω/mm. The finer-mesh pair brackets Antsolve's −28.636 Ω/mm.

## Independent checks

For $e^{j\omega t}$ use $k=6.283185308 f_{MHz}/299.8$, $\eta=376.73$ Ω
and $G=e^{-jkR}/(4\pi R)$. Piecewise linear hats $u,v$ carry total current
along meridional arc length and vanish at the two rims. With $G_n$ the
azimuthal average of $G\cos(n\phi)$ and $t$ a unit tangent, the tested
electric-field operator is

$$
\frac{j\eta}{k}\iint
\left[k^2 u v(t_z t'_z G_0+t_r t'_r G_1)
 - \frac{du}{ds}\frac{dv}{ds'} G_0\right] ds\,ds'.
$$

The static averages use complete elliptic integrals. Gauss rules integrate
the propagation remainder and graded triangles resolve touching panels.
The companion coaxial cavity study uses the same meridional
principle. Here the independent uniform-tube result at 299.792458 MHz
is within 0.0042 Ω of the [spectral solution](../../galerkin/reference.md).
Raising all quadrature orders by three on the 220-panel step changes
impedance by less than 0.000005 Ω. Raising the orders by two on the
523-panel high taper changes it by 0.00016 Ω. The [radiation integral](observations.py)
uses $J_0$ for axial and $J_1$ for radial moments. Relative to accepted
power, shell and bridge mismatches stay below $3\times10^{-10}$. The
tied model omits a physical current path and reaches $2.54\times10^{-6}$.

At step 14 the [shoulder charge](edge.csv) is −2.59 − j11.36 fC, giving
$|I_{in}-I_{out}|/|I_{in}|=0.224\%$. The identity
$I_{in}-I_{out}=j\omega Q$ follows from summing panel charges. Log slopes
of absolute line charge on panels 4–8 from the outer edge reach −0.332
and −0.336 on the cylindrical and radial faces, consistent with
[Davidson and Wilton, Figs. 2–4](https://doi.org/10.1109/OJAP.2026.3707315).

Surface meshes multiply the original axial counts by 6 then 12 for steps
and 3 then 6 for tapers. Each shoulder starts with twice that multiplier.
Dyadic grading toward leg ends has depths 7 then 10 or 6 then 8 respectively,
with extra cuts to match adjacent cells. The edge check continues to
16× at depth 11. Shell refinement moves complex impedance by at most
0.050% and resonance by 0.0036%. Secants within 10% of nominal frequency
or half-length stop at $|X|<10^{-5}$ Ω. These are observed changes,
without a rigorous bound or experimental calibration.

From the repository root with NumPy, SciPy and PyTorch installed, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.tube.study --check
python -m experiments.physics.tube.study --write /tmp/antsolve-tube --check
```

The first command checks the five tables and replays focused controls.
The second regenerates all data. Fields are peak V/m and A/m. Power
error is radiated divided by accepted power minus one. Signed steps in
the equal-radius rows denote one-sided differences.
