# How much current crowds the inside of a bend?

The axial current density on the inside of a 10 mm elbow is about
**75% higher** than on the outside. Allowing that variation around
the circumference changes the feed impedance by just **0.133 Ω**
on the 62-panel mesh. The change in impedance alone understates
this local effect.

| Axial panels | Angular order | Unknowns | Impedance (Ω) | Inside / outside magnitude |
| ---: | ---: | ---: | ---: | ---: |
| 31 | 2 | 336 | 47.30438 + j15.30694 | 1.76017 |
| 62 | 0 | 123 | 47.32857 + j15.54611 | 1.00000 |
| 62 | 1 | 431 | 47.32273 + j15.41397 | 1.76927 |
| 62 | 2 | 677 | 47.32272 + j15.41366 | 1.75002 |
| 124 | 2 | 1,359 | 47.32525 + j15.42827 | 1.74705 |

At angular order 2, doubling the number of panels changed impedance
by 0.1083 Ω on the first step and 0.0148 Ω on the second. At fixed
62 panels, raising angular order from 1 to 2 changed impedance by only
0.00031 Ω, while moving the current ratio by about 1.1%.

All five rows passed the [comparison](assess.py). The largest relative
differences from the archived calculation were $2.17\times10^{-10}$
in impedance, $1.94\times10^{-10}$ in the complex field vector and
$3.13\times10^{-10}$ in the current profile. The receive and transmit
results agreed to within $4\times10^{-15}$ relative. The maximum
fractional difference between feed power and integrated radiation was
below $10^{-14}$.

## The experiment

Keep a 1 mm radius open tube and a quarter turn of 10 mm centerline
radius. The tips are at $(0,0,-0.25)$ and $(0.25,0,0)$ m. Apply 1 V
peak in the direction of increasing $z$ from −50 to −25 mm at
299.792458 MHz. The [fixture](geometry.py) keeps the geometry and
source fixed when changing the axial mesh and angular order.

The [study](elbow.py) uses the installed Antsolve surface solver. Every
panel carries the same angular order. The mean axial current includes
a quadratic term. Each nonzero order adds both angular phases. The
inside and outside values in [the data](elbow.csv) are the local axial
surface current density multiplied by the circumference. Their ratio
measures crowding. The mean is the axial current integrated
around a complete ring.

The [earlier study](../../bends/methods.md) shares the surface equation,
basis and singular integration method. Its [impedances and complex
fields](../../bends/evidence/surface.csv) and [current
profiles](../../bends/evidence/turns.csv) are implementation checks.
The calculations use order 12 here and order 8 in those tables.
For the same mesh, compare the impedance and the complex Euclidean
norms of the changes in four field components and three cut values.
Require each relative change and the real-power mismatch below
$10^{-5}$. The field components use $(\theta,\phi)=(90°,90°)$ and
$(45°,0°)$, two polarizations per direction. Check the symmetry null
$|F_\phi(45°,0°)|$ separately against $10^{-8}$ V. Illuminate from
the first direction with electric phasor $\hat\theta+0.6j\hat\phi$
in V/m. Require the short-circuit current multiplied by
$-jk\eta/(4\pi)$ to recover $F_\theta+0.6jF_\phi$ within $10^{-8}$
relative error.

## Independent checks on field integration

The [tests](../../../tests/joint/test_route.py) prescribe currents
without solving for them. A tilted observation of a quarter turn tests
the surface metric and the phase at the global origin. For a straight
tube with triangular axial pulse of area $L$ and angular dependence
$\cos(m\phi)$, the axial Fourier integral at broadside is
$L j^m J_m(ka)$. The tests include orders 0 and 9. PyTorch forward
and reverse derivatives of the complex transmit and receive signals
are checked against a centered change in position, direction and current.

For observation away from the metal use $g=e^{-jkR}/R$. The
[near-field integral](../../../antsolve/solvers/joint/_round_fields.cpp)
uses the integrated surface divergence and one derivative of $g$.

$$
\frac{4\pi}{\eta} E = -j\int_S
\left(kg J + \nabla g\,\frac{\nabla_S\cdot J}{k}\right)dS,
\qquad 4\pi H = \int_S \nabla g\times J\,dS.
$$

The tests evaluate the full electric dyadic Green function directly
on the same prescribed current, using two derivatives of $g$ and no
divergence coefficients. They also check the magnetic jump across a
straight tube and the flux out of a box against integrated radiation.

The axial rule subdivides where the strip is large compared with
the distance to the observation or the wavelength. Close to a ring the
angular rule concentrates points near the observer. Even at large
distances it must still resolve phase variation around the ring.
The [plane-wave rule](../../../antsolve/solvers/joint/round_fields.py)
uses the bound $|J_l(ka)| \le (ka/2)^l/l!$ to set a minimum angular
sample count. The surface itself is excluded from the near-field
diagnostic. The hollow interior of an open tube is accessible.

## Reusing the routing geometry

The [doublet](geometry.py) runs from the negative $x$ tip down the
negative $y$ leg, across the continuous 40 mm drive at $z=1$ m and up
the other leg. A positive exchange of 1 m gives 9 m and 11 m arms.
For the standard 50 mm center spacing the support center is at
$y=36$ mm plus the requested air gap. Its open rims are at 2 m and
14 m in height. Translate it along $y$ to vary the clearance. The
default 40 axial intervals grade quadratically toward both ends.

## Reproduce

From the checkout root, the saved comparison needs only Python.

~~~sh
python -m experiments.assembly.route.assess
~~~

For new solves use NumPy, CPU PyTorch and a C++17 compiler.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_route
python -m experiments.assembly.route.elbow > /tmp/elbow.csv
python -m experiments.assembly.route.assess /tmp/elbow.csv
~~~
