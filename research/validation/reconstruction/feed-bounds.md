# Can an unknown feed explain the difference?

Moving the reference plane along an ideal 50 Ω line cannot explain the
[2450 MHz dipole readings](../wall/README.md). Even if we could choose
a different electrical length for each liquid, the impedance would
still miss by **about 6.76 Ω and 9.04 Ω** at best. A more general
matching network is a different hypothesis. The pair of readings at
that frequency does not rule out an unchanged passive network with loss.

We tested these explanations after seeing the observations. The original
predictions, comparisons and dimensions stay fixed. All calculations
below use the models and readings in the [joined table](README.md).
No new field solves or fitted circuit values enter the test.

## Reference plane on a line of known impedance

A length of ideal transmission line changes the phase of reflection.
At real reference impedance $Z_0$ it preserves
$g=|(Z-Z_0)/(Z+Z_0)|$. All impedances reachable from a prediction
therefore lie on a circle with real center $c$ and radius $r$,

$$
 c=Z_0(1+g^2)/(1-g^2),\qquad r=2Z_0g/(1-g^2).
$$

The smallest distance from a measurement $z$ to this circle is
$\big||z-c|-r\big|$. For admittance use $Y_0=1/Z_0$ in consistent units.
When comparing a pair we allow the phases to differ. This grants more
freedom than shifting both planes by one common distance.

| Tank dipole | Original head error, Ω | Best possible along line, Ω | Original body error, Ω | Best possible along line, Ω |
|---|---:|---:|---:|---:|
| 835 MHz | 5.44 | 0.11 | 4.13 | 2.74 |
| 900 MHz | 5.08 | 2.60 | 5.36 | 4.76 |
| 2450 MHz | 14.45 | 6.76 | 14.73 | 9.04 |

These numbers use Antsolve's round tubes and the assumed wall. Another
characteristic impedance gives another circle. A discontinuity at an
aperture can excite fields beyond the uniform line mode. The result
only addresses propagation along an ideal matched line.

## Any fixed passive linear connection

The same dipole remained in place for the two liquids at each frequency.
Allow any linear passive two-port between the modeled feed point and
the reported plane. It can depend on frequency. It must stay fixed
within a pair and must couple to the antenna only through the modeled
terminal. If a cable radiates into the tank, for example, the liquid
can change that coupling and the assumption can fail.

Apply [the two-wire experiment's passivity test](../../../experiments/lab/bench/passive.md)
at each frequency. For two complex impedances, or two admittances,
define the dimensionless separation

$$
 d(a,b) = \frac{|a-b|}{|a+\bar b|}.
$$

It is invariant under conversion between impedance and admittance.
Eliminating the load from a two-port maps the open disk of passive
reflection coefficients into itself analytically. By the
[Schwarz–Pick inequality](https://math.vanderbilt.edu/zhengd/PAMS2004.pdf#page=2)
this cannot increase the separation. A lossless connection with
nonzero transmission preserves it. The test runs from modeled loads
toward measured readings. An inverse calibration adjustment need
not be passive in that direction.

| MHz | 2013 measured | NEC-2 | OpenNEC | Antsolve wire | Antsolve tube and wall | 2014 check |
|---|---:|---:|---:|---:|---:|---:|
| 835 | 0.05253 | 0.04834 | 0.04834 | 0.04834 | 0.04780 | 0.02677 |
| 900 | 0.03784 | 0.04955 | 0.04955 | 0.04955 | 0.04905 | 0.02655 |
| 2450 | 0.03521 | 0.03746 | 0.03745 | 0.03763 | 0.03818 | 0.04075 |

All four predictions put the 835 MHz pair closer than the 2013 readings.
The two Antsolve predictions deliberately use different physical models.
At least one reading must remain off by 0.236 Ω with the wall model
under the passive connection assumption. The corresponding bounds for
900 and 2450 MHz are zero. If the connection must be lossless, the
bounds become 0.236, 0.549 and 0.153 Ω. These small discrepancies are
sensitive to the experiment. The [second calibration](../liquid/README.md)
would reverse the passive decision at 835 and 2450 MHz if the material
inputs were unchanged. The liquid properties for that date were not
reported, so it supplies context only.

## Two mountings on the same box

For the [monopole on a box](../bond/README.md), try the more restrictive
hypothesis that the same connection works at both mounting positions
even after moving the rod. The first five columns of numbers give
separations. The final column gives the minimum error on at least one
of the two admittances for the bonded model under this hypothesis.

| MHz | Measured | NEC-2 | OpenNEC | Antsolve wire | Antsolve bonded | Passive lower bound, mS |
|---|---:|---:|---:|---:|---:|---:|
| 1060 | 0.5012 | 0.4828 | 0.4828 | 0.4921 | 0.4793 | 0.438 |
| 1120 | 0.4171 | 0.3963 | 0.3963 | 0.4077 | 0.3958 | 0.695 |
| 1140 | 0.3879 | 0.3685 | 0.3685 | 0.3801 | 0.3719 | 0.521 |
| 1160 | 0.3679 | 0.3416 | 0.3416 | 0.3533 | 0.3507 | 0.536 |
| 1180 | 0.3538 | 0.3159 | 0.3159 | 0.3275 | 0.3316 | 0.624 |
| 1200 | 0.3226 | 0.2919 | 0.2919 | 0.3032 | 0.3135 | 0.227 |
| 1280 | 0.2791 | 0.2144 | 0.2144 | 0.2238 | 0.2407 | 0.552 |
| 1340 | 0.1966 | 0.1785 | 0.1785 | 0.1860 | 0.1984 | 0.000 |

On the central readings the separation grows at seven of eight
frequencies for the bonded model and at all eight for each wire model.
The necessary error is below 0.70 mS in every bonded case. The readings
were digitized twice and have no stated uncertainty. These bounds do
not resolve the 13.94 mS center error at 1140 MHz. They test a shared
connection and leave open effects specific to each mounting.

## Computing the bound in ohms or millisiemens

Allow each reading to move by at most $e$ in the complex plane,
with $e$ smaller than both real parts. We want the smallest $e$
that makes the two separations compatible. In the right half-plane
the distance $D=2\operatorname{atanh}d$ obeys the triangle inequality.
An ordinary disk centered at $a=x+jy$ with radius $e$ is a disk in
this metric with center and radius

$$
 a'=\sqrt{(x-e)(x+e)}+jy,\qquad s_a=\operatorname{atanh}(e/x).
$$

Substitution in the definition of $d$ recovers the ordinary circle.
Connect the new centers by a geodesic and extend it in both directions.
The range of distances achievable in the two disks is exactly

$$
 [\max(0,D(a',b')-s_a-s_b),\; D(a',b')+s_a+s_b].
$$

For a passive connection only the lower endpoint has to be at most
the model distance. For a transmitting lossless connection the interval
must contain that distance. The allowed disks are nested, so bisection
in $e$ yields the lower bound. A zero bound gives no evidence that the
real connection has the required response.

Run with standard Python from the checkout. The tests include a direct
search of the reference-plane circle and both reading circles.

```sh
python -S -m research.validation.reconstruction.feed_bounds
python -S -m unittest research.validation.reconstruction.test_feed_bounds
```
