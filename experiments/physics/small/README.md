# Can the solver see a weak induced current?

**Power balance missed a 56% discrepancy.** At 749.5 Hz on the 10 cm
square with 32 cuts per side, Antsolve gave −2.40995 pA/Hz for the
imaginary part of midpoint current divided by frequency. Testing the
circulating current directly gave −1.54244 pA/Hz. Both balanced
radiation and input to within $10^{-14}$ on this case. One floating-point
step up in frequency moved the first answer to −2.35292 and left the
second unchanged at the precision shown.

This tests the [small-antenna proposal](../../../research/physics/electrically-small.md)
on Antsolve `22890bf`. [Burke §2.4](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
motivates the geometry and constant loop test. All data are calculations
here, without measured or external solver inputs.

## Driven dipole and passive square

The 1 m dipole follows +x through the origin. A uniform 1 V peak rise
covers the central 10 mm of continuous metal. Its radius is 1 mm.
The square starts at $(-s/2,0.2s,0)$, follows +x along the near side,
then turns toward +y. Its side is $s$ metres and wire radius $s/1000$.
Both conductors are perfect in free space. The probe averages both
traces at the near-side midpoint under the $e^{j\omega t}$ convention.

| Side | Initial cuts per side | Antsolve | Direct cycle | Dipole residual | All sources |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 m | 32 | −1.84154 | −1.83958 | 0.284% | 0.492% |
| 10 cm | 8 | −1.60785 | −1.54213 | 0.764% | 6.56% |
| 10 cm | 16 | −1.60390 | −1.54242 | 1.003% | 7.48% |
| 10 cm | 32 | −2.40995 | −1.54244 | 0.729% | 90.23% |
| 10 cm | 11/15/19/23 | −1.60906 | −1.54247 | 1.135% | 5.96% |

Entries show $\operatorname{Im}(I)/f$ in pA/Hz at 749.5 Hz with 16
cuts per dipole arm. Antsolve adds corner and end grading. The [full sweep](square.csv)
covers 749500 through 749.5 Hz by decades, or $10^{-2}$ to $10^{-5}$
wavelengths around the larger square and one tenth as much around
the smaller. Lower-frequency stress cases show irregular breakdown.
At 0.7495 Hz both 32-cut ordinary samples read zero while the split
changed by under one part per million from 7495 Hz. These samples
do not establish a smooth $1/f$ failure law.

A scalar gradient integrates to zero around a closed path.
For ordinary coefficients $x$ and cycle weights $u$, subtract the
vector-potential row $v$ from the total row $u^T Z$ before multiplying
by $x$. The residual includes quadrature and roundoff. Percentages
use the magnitude of the dipole's inductive voltage $v_d x_d$ as
denominator. **Check both dipole columns and the complete residual.**
The 32-cut case passes the proposed 1% trigger on the dipole alone
with just 1.84 pV of inductive drive. Refining the dipole to 64 cuts
per arm brought the two residuals to 6.52% and 104%.

With 16 cuts per arm, summing local constant tests before spline
projection in extended precision left a 77.55% residual. Evaluating
the ordinary coefficients with centered trigonometric functions gave
−2.41009 pA/Hz. Improving only the final sample would miss the error.
The revised assembly reduced the matrix condition number from
$2.02\times10^{15}$ to 5280.

## What worked

* [The cycle identity](identity.csv) held for unequal spans, reversed
  wires, different radii and a shared edge with an open spur.
  The largest errors in $(A-q,hB,h^2 C)$ and its derivative under
  vertex and radius changes were $3.0\times10^{-16}$ and
  $1.3\times10^{-16}$. Centered differences checked weight derivatives
  to $1.1\times10^{-11}$ absolute.
* [The prototype](split.py) keeps the ordinary tree block. It replaces
  one spline per cycle by exact local constants and assembles rows
  and columns touching cycles from the [vector potential](vector.py).
  Antsolve's pair selection, receiver panels, orders and cylinder
  correction stay fixed. A degree-eight expansion avoids subtracting
  nearly equal source moments. Trial and test scales are
  $1/\sqrt{k\ell}$ on cycles and $\sqrt{k\ell}$ on the tree for
  $\ell=1$ m. Voltages and loads use the same basis.
* Power uses six Gauss points per interval and 8 × 16 directions,
  with `expm1` for circulation. In [square.csv](square.csv), `old`
  is the ordinary sample, `old_stable` uses centered functions, `new`
  uses the split and `volts` is $v_d x_d$. The `local_` columns precede
  spline projection. Power errors equal $P_{rad}/P_{in}-1$.

## Independent checks

[Static pulse charges](static.py) use analytic averages of the reduced
Coulomb kernel. Enforce equipotential metal outside the linear feed
transition and zero net charge on each conductor. Integrate continuity
to get $I/(j\omega)$ and choose the additive current on the square for
zero linked flux using interval-average currents. This model omits
the cylinder correction. [With 128 intervals per side and arm](static.csv),
it gives −1.83902 and −1.54119 pA/Hz. The split with 32 side and
64 arm cuts gives −1.83961 and −1.54152. Both differences are under
0.04%. Pulse refinement is nonmonotone, so this checks scale and sign.
A separate [static self-inductance integral](square.py) includes the
tapered ring correction. It gives 4.9080794 and 0.49080794 µH, the
references for `L_rel`.

[Two-port mutual inductance](mutual.csv) uses equally oriented polygons
inscribed in circles of 1 m radius, separated by 1 m. Invert the admittance from
two unit drives across 10 mm and divide mutual reactance by $2\pi f$. At 29.98 kHz
and 1 mm wire radius, 128 sides give 493.8231 nH and −718.0860 nH/m.
[Maxwell's angular integral](https://dlmf.nist.gov/19.34#E1) and its
derivative give 494.0785 nH and −718.3657 nH/m with the SI factor
$\mu_0/(4\pi)=10^{-7}$ H/m. Both errors are below 0.052%.
Doubling from 64 sides changed each by under 0.15%. Spacing slopes
use extrapolated centered differences at 1 and 0.5 mm, with automatic
checks through 64 sides agreeing within $6\times10^{-13}$ relative.
Straight-edge cuts varied separately. The joint limit removes
leading terms in $N^{-2}$, wire radius squared
and frequency squared. It gives 494.066 nH and −718.347 nH/m. The
remaining 26 parts per million are consistent with the NEC ratio of
wave impedance to wave speed.

[Series tuning](tuning.csv) uses a 16-sided loop of 0.5 m circumradius
and 1 mm wire radius. The fixed 10 mm feed and load span two intervals.
The [component law](../../../antsolve/kernels/loads.py) gives 18.01009 nF
for resonance at 600 kHz with 0.10 Ω series resistance. Of 4.999985 W
input, 14.643 µW radiates. We checked impedance increment, load loss
and radiation against bare resistance at 594, 600 and 606 kHz.
Real and imaginary impedance slopes in Ω/Hz and Ω/m use extrapolated
centered steps of 0.2% and 0.1% at fixed capacitance and mesh. The
largest discrepancy with automatic derivatives was $6.3\times10^{-8}$
relative. The component law held within $9\times10^{-15}$ Ω and
radiated power agreed within $1.7\times10^{-11}$ relative.

## Limits and reproduction

Keep the coupled case for regression. This prototype assumes known
disjoint cycles, constant radius per conductor, half-lengths below
0.01 rad and pair extents below 0.1 rad. Shared-edge checks cover
the identity only. The comparison still requires an ordinary
factorization. Next test automatic cycle selection, shared-edge solves,
excitation scaling and field recovery. See [Merlini et al.](https://usncursi.org/archive/aps-ursi/2018/papers/1636.pdf)
and [Hofmann et al.](https://doi.org/10.1109/TAP.2023.3247896).
Winding losses and capacitor parasitics are outside this test.

From the repository root with NumPy, PyTorch and SciPy, run focused
checks or regenerate the five tables. The recorded run used Python 3.12.3,
NumPy 2.5.5, PyTorch 2.13.0+cpu and SciPy 1.16.3. Low-frequency results
can depend strongly on the numerical libraries.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.small.study --check
python -m experiments.physics.small.study --write
```
