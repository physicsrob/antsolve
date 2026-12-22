# Where the ground error comes from

**Prototype a direct Sommerfeld integral for low wire pairs and a separate
finite-radius image correction.** In a horizontal tube test three radii above
a highly conductive half-space, Antsolve missed the complex reflected reaction
by only 0.35% but missed the work by **39.7%**. Most of the reaction is
imaginary. Both its real part and the slope of the real part matter.

This tests the [Sommerfeld proposal](../../../research/physics/sommerfeld.md)
against the GN 2 path at `22890bf`. All new calculations are experiments.
The backend is unchanged.

## One open wire with a known current

Put a horizontal tube of radius $r=0.001\lambda$ and length $L=0.02\lambda$ at center
height $H$. Use its [single open basis](../../../antsolve/solvers/sinusoidal.py),
$I(t)=[\cos(kt)-\cos(kL/2)]/[1-\cos(kL/2)]$ A. Current is uniform around
each circle, peaks at 1 A and vanishes at the ends. This fixes the current
while we change just the reflected field. Add the **same** free-space
radiated power to half the real reflected reaction for every method.

The entries are absolute errors as percentages of total power crossing into
the air and soil. Each medium is a synthetic relative permittivity in the
$e^{+i\omega t}$ convention. The middle seawater case matches the project's
$\epsilon_r=81$, 5 S/m convention at 299.8 MHz. The last medium stresses high loss.

| Medium | $H/r$ | Antsolve | Direct axis | + exact static rings | + dynamic term |
| --- | ---: | ---: | ---: | ---: | ---: |
| $13-0.2998i$ | 3 | 0.537% | 1.39% | 0.00056% | 0.0000078% |
| $13-0.2998i$ | 1.05 | 6.33% | 2.80% | 0.00048% | 0.000022% |
| $81-299.8i$ | 3 | 4.33% | 1.44% | 0.0283% | 0.000082% |
| $81-299.8i$ | 1.05 | 8.64% | 2.78% | 0.0179% | 0.000060% |
| $80-5064i$ | 3 | 39.7% | 0.817% | 0.354% | 0.00218% |
| $80-5064i$ | 1.05 | 50.8% | 1.54% | 0.415% | 0.00342% |

[Ten tube cases](tubes.csv) include $H/r=1.25$ and 12. Across them the
worst relative error in $dP/d\log H$ fell from 63.1% in Antsolve to 0.00484%
with the dynamic term. [Antsolve](default.py) uses the package trial map,
`assembly.fields`, the image part of `cylinder.correct` and forward-mode
differentiation. Increasing its integration order from 12 to 20 changed
work by less than $5\times 10^{-13}$ of reference power.

**The error has two sources.** At 1.05 radii over ordinary soil the
[local image and cylinder](../../../antsolve/solvers/integrals/cylinder.py)
contribution was 0.487 Ω low in the real part. The table contribution was
only 0.0031 Ω below a direct integral on the same displaced ray. In the
high-loss stress case those differences were 0.063 Ω and 1.157 Ω. There
the table gave 0.359 Ω against 1.516 Ω on the displaced ray and 1.559 Ω on
axis. The reference local term here is the scaled perfect-conductor image
on axis plus the exact static ring difference. That split leaves a small
dynamic ring contribution separate.

[The independent tube integral](tube.py) uses full circular averages in
the plane-wave spectrum. It computes downward Poynting flux using the
**transmitted** fields in the lower medium, including waves evanescent in
air. At 1.05 radii in ordinary soil, 3.858 W of the 3.880 W total came
from those waves. Power balance closed to $1.2\times 10^{-15}$ relative. The
identity shares its quadrature with the reaction, so we also changed
spectral panels, orders and tail lengths. Work, complex reaction and its
height slope moved by at most $8.2\times 10^{-10}$ relative. Independent spatial
integrals verified the axis and static correction within $4\times 10^{-12}$.

## Does the second subtraction work?

Yes, especially for close points with little vertical separation. A hard
cutoff can still fail. Let $a=k(z+z')$ and $b=k\rho$ in air radians. The table
gives the largest relative row error in the residual after the first image.
Rows are the dyad and its two spatial derivatives. The first two numerical
columns use the same hard horizontal wavenumber cutoff $u=128$.

| Medium | $(a,b)$ | One image | Second subtraction | Adapted integration |
| --- | --- | ---: | ---: | ---: |
| Ordinary soil | (0.005, 0.005) | 0.921 | 1.55e−8 | 2.53e−14 |
| Ordinary soil | (0, 20) | 14.8 | 1.42e−6 | 4.06e−12 |
| High loss | (0.005, 0.005) | 0.926 | 0.00183 | 8.4e−16 |
| High loss | (0, 20) | 117 | 1.38 | 6.78e−12 |

[Forty point tests](points.csv) cover lossless and low-loss media,
vertical alignment and grazing. A separate matched-medium test checks
zero reflection. It excludes the material derivative at zero contrast.
A smooth cutoff graded by separation succeeded even with just the first
image. With a shorter integration interval, the second subtraction cut
the ordinary-soil error at $(0,0.01)$ from 0.0237 to $2.2\times 10^{-14}$. For
large lateral distances in conductive media it can amplify cancellation.
Keep the one-image calculation as a control.

The adapted rule differed from a [separate deformed contour](reference.py)
by at most $7.1\times 10^{-13}$ in value, $1.2\times 10^{-10}$ in spatial derivatives,
and $9.1\times 10^{-10}$ in complex permittivity derivatives. An exact interface
identity including the direct wave checked the sign and scale independently.
[Derivation and numerical choices](derivation.md) give the details.

## From points to intervals

[All nine products](wires.csv) of $1,\sin(kt),\cos(kt)-1$ were integrated
in space and checked against [analytic axial Fourier transforms](wire.py)
with direct TE and TM coefficients. The cases include the existing
[skew regression](../../../tests/test_solver_soil_gradients.py), two low
crossing wires whose horizontal projections coincide at a quadrature node,
and a tilted pair over the high-loss medium. Maximum relative error was
$5.2\times 10^{-14}$ in the complex block and $2.6\times 10^{-12}$ per entry.
Analytic height, yaw, sideways translation and log-frequency derivatives
agreed with centered differences to $5.1\times 10^{-10}$ and with both one-sided
differences to $2.5\times 10^{-9}$ in block norm. Frequency moves the basis and
the imaginary part of permittivity at fixed conductivity.

## Before changing the solver

1. Replace the table residual and local image **together** in a research
   wire block. Start on axis. Add the static ring difference once, then the
   dynamic term. Adding this correction to the current displaced-ray
   path would count part of the radius effect twice.
2. Test unequal radii, skew and multiple intervals with current continuity
   and endpoint terms. Verify reverse derivatives, smooth quadrature changes
   and cost on practical meshes. Revisit whether the second subtraction
   pays for itself after tiling.
3. Compare the [driven low dipole](../lowwire/README.md) with the
   [original protocol](../../solvers/default/ground-protocol.md).
   The driven study checks impedance, radiated fields and power.
   Neither study establishes the accuracy of a uniform-ring model
   near contact or resolves current crowding. Every tube had positive
   clearance. Separated interface point limits describe no electrical contact.

## Reproduce

From the repository root with NumPy and SciPy, the focused check runs a small
subset. The full study also needs Torch. Append `--write` to regenerate CSVs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.earth.study --check
python -m experiments.physics.earth.study points
python -m experiments.physics.earth.study wires
python -m experiments.physics.earth.study tubes
```

All evidence is generated from the formulas and synthetic cases here.
CSV error columns are fractions. Tube powers use watts, reactions use ohms
and `slope` compares the real log-height derivative. Point columns prefixed
with `raw` retain only the first image subtraction. Those prefixed with
`sub` use both. No measured data or external simulator output is used.
