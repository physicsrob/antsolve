# A resonance inside a solid metal sphere

**Keep the [open-sheet result](../disk/README.md) specific to open sheets.**
At one narrow frequency the electric field integral equation (EFIE) on
320 triangles misses complex backscatter by **102%** while scattered and
extinguished power agree within **0.63 parts per million**. A nearby
frequency gives a plausible field and the wrong sign for its slope.

This follows the [closed-body proposal](../../../research/physics/conducting-surfaces.md#decision-tests-and-difficulty).
It uses an independent triangle model outside both shipped solvers.
A plane wave in air travels along $+z$ with peak $E_x=1$ V/m. The
perfectly conducting sphere has radius $a=1$ m. The variable $x=ka$
sets the frequency. The analytic reference is [Mie scattering](method.md#reference).

## Why a frequency sweep can miss it

A current can sustain a cavity field inside a closed surface while
radiating nothing outside. The exterior electric boundary condition
alone cannot determine the amplitude of such a current. On a finite
mesh it leaks into the computed exterior field. The solid sphere has
**zero total field inside**, incident plus scattered, at every frequency.

The [first electric dipole mode](method.md#locating-a-mode) of the exact sphere
is at $x=2.74370727$. Locate its discrete counterpart separately on
each mesh. Each row of the [study](sphere.csv) below follows the same
mode at a **different** frequency. The polyhedra match the sphere volume.

| Triangles | Located $ka$ | Estimated half-width in $ka$ | Center field magnitude (V/m) | Complex backscatter error | Power mismatch (ppm) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 2.744700747 | $2.59\times10^{-6}$ | 512 | 61.8% | 1.36 |
| 180 | 2.744123208 | $2.21\times10^{-7}$ | 2,118 | 94.8% | 0.73 |
| 320 | 2.743900086 | $3.99\times10^{-8}$ | 5,162 | 102.5% | 0.63 |

At 180 triangles, moving one estimated half-width in either direction
reduces the center field to about 1,500 V/m. A change in integration
rules moves the located peak by $3.0\times10^{-9}$ in $ka$. Leaving the
vertices on the nominal sphere instead moves it to 2.80038. This
sensitivity to shape makes a fixed frequency grid a poor search tool.

## A misleading optimization direction

At the [NEC guide's rounded value](https://q82.uk/projects/cebik/modelling/86.%20NEC-2%20Manual%20Sample%20Files.pdf#page=6)
of $ka=2.744$, the 320-triangle EFIE misses the complex back field
by 1.06%. It misses the [complex slope](slopes.csv) by 144%. Hold the
radius fixed and differentiate $F=r e^{jkr}E_{\rm scat,x}/(a E_{\rm inc,x}(0))$
in the backward direction with respect to $ka$. The following values
use a centered step of $5\times10^{-6}$.

| Calculation | Real slope | Imaginary slope |
| --- | ---: | ---: |
| Mie series | −0.330 | −1.298 |
| EFIE, 180 triangles | +6.208 | −1.298 |
| EFIE, 320 triangles | +1.604 | −1.290 |
| EFIE with center electric constraint, 320 triangles | −0.327 | −1.295 |

Halving the step from $10^{-5}$ changes the third row's real slope from
+1.619 to +1.604. The positive slope persists even at $2\times10^{-5}$.
At $ka=2.9$, away from this mode, the 320-triangle EFIE center field
falls to 0.00134 V/m and backscatter error is 1.24%.

## Two ways to suppress the mode

At the 320-triangle peak, compare a [penalty on the interior electric field](method.md#interior-controls)
and a conventional [combined electric and magnetic equation](method.md#combined-equation).
The interior probes
are six points on the Cartesian axes, each 0.35 m from the center.

| Method | Estimated condition number in 1-norm | Probe RMS $E$ (V/m) | Backscatter error | Power mismatch |
| --- | ---: | ---: | ---: | ---: |
| Electric | $3.37\times10^8$ | 4,410 | 102.5% | 0.000063% |
| Electric plus center constraint | 134 | 0.00049 | 1.01% | 0.00000066% |
| Magnetic | 1,117 | 0.194 | 57.8% | 1.09% |
| Equal electric and magnetic weights | 38 | 0.00551 | 3.02% | 2.42% |
| Magnetic weight 0.01 | 1,049 | 0.0129 | 1.01% | 0.0505% |

The center constraint fails on [a different mode](second.csv). At
$ka=4.49335875$ on 180 triangles it leaves just 0.00044 V/m at the
center while the other probes see **5,126 V/m RMS**. Backscatter error
is 180%. Constraining the central magnetic field instead brings that
error to 0.42%. Choosing the constraint to match the known mode is a
diagnostic. Even testing both fields at one point can miss higher modes.

**Next test.** Compare a [regularized combined equation](https://arxiv.org/abs/1903.08217)
against both modes, then against a nonspherical closed conductor.
Track exterior amplitude and slope, power, and both fields at multiple
interior points. Keep the two weights above as controls. Neither one
establishes a generally safe choice.

## Reproduce

From the repository root use Python, NumPy, SciPy and a C++17 compiler
with OpenMP. The first command runs seven focused tests. The other two
regenerate the three evidence tables.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.closed.test_closed
python -m experiments.physics.closed.study --write
python -m experiments.physics.closed.controls --write
~~~

[Equations, sources and numerical checks](method.md)
