# Separating a passive response from a physical explanation

The [protocol](protocol.md) preceded fitting. The marker readings and
earlier solver discrepancies were known. The flexible networks and
Peters and Richmond comparison below are exploratory follow-ups.

## Four simple circuits

Use peak phasors with time dependence $e^{j\omega t}$, $x=L/\lambda_0$,
$L=203.2$ mm and $c_0=299.8$ Mm/s. Put $u=jx/p$. The
[admittances](circuit.py) in mS are

$$
Y=\frac{g}{Q}\frac{u(1+a u/Q)}{1+u/Q+u^2}+j K C x,
\qquad K=2\pi(299.8/0.2032)10^{-3}.
$$

Here p is the electrical length at the natural frequency, g the
conductance there, Q the pole quality factor and C in pF a possible
input capacitor. The denominator is stable for positive Q. With
$a=0$ the first term is a series RLC. With $a=1$ it is the
[three-element electric dipole circuit in Fig. 1](https://fides.fe.uni-lj.si/~arpadb/rnv/antenna-model.pdf#page=1)
labelled Chu. Its series capacitor feeds a parallel R and L. Its
effective series resistance rises quadratically at low frequency.
For each topology try both C = 0 and C free. Every element is passive.

For each marker let y denote its ordinate and f the corresponding
component of the trial response. Fit one horizontal displacement h
in units of dx per marker, with $|h|\leq 1$. Minimize

$$
\sum_i h_i^2 + \sum_i \left[
\frac{f_i(x_i+h_i\,dx_i)-y_i}{dy_i}\right]^2 .
$$

The [fits](fits.csv) use bounded least squares with analytic derivatives
from two fixed starts. Keep the lower objective. No circuit parameter
reached a bound in the measured fits. The procedure neither proves a
global minimum nor assigns a probability distribution to graph errors.
Giving every marker independent horizontal freedom may be optimistic
for a shared axis error.

To score a prediction, take the minimum and maximum of its component
over the entire horizontal interval, testing both ends and every
interior stationary point. For example, G has its maximum at $x=p$
for a series RLC and at $p/\sqrt{1-1/(2Q^2)}$ for Chu. The derivative
numerator of B is polynomial. Report a miss only if this range and
the vertical interval do not touch. The reported signed error is
prediction minus reading at the plotted center. The signed gap is
the separation of intervals, zero for overlap.

Each block test removes one component at a time on either x =
0.370–0.413 or 0.452–0.490. Each individual test leaves one marker out.
Here are the [held-out results](shoulders.csv) as misses for the three
renderings, in Burke, Miller and Burke, Jiao order.

| Circuit | Four shoulder folds (10, 10, 8 points) | One marker out (25, 24, 24 points) |
| --- | --- | --- |
| Series RLC | 6, 6, 6 | 17, 14, 19 |
| Series RLC + C | 6, 5, 6 | 15, 13, 17 |
| Chu | 6, 6, 4 | 16, 14, 14 |
| Chu + C | 4, 3, 4 | 10, 7, 8 |

For the [simulated controls](controls.csv), interpolate the existing
[wide sweep](../delta/method.md) of the nominal sheet by local cubic
interpolation of impedance. Sample its G and B separately on the
three graph grids, with identical reading allowances. Use the four
shoulder folds on the unperturbed simulation. To isolate known
changes, evaluate $Y(x)+jK(0.2)x$, $1/(1/Y(x)+0.005)$
and $Y(x/1.015)$ separately, with Y in mS and the added resistance
in kΩ. The [paired sensitivity fits](effects.csv)
start at the corresponding nominal Chu + C solution and use all
points. These are deterministic controls without measurement noise.

## Where the capacitance goes

An input capacitor is exactly interchangeable with part of a
[form of the dipole circuit proposed by Tang, Tieng and Gunn, Fig. 3](https://fides.fe.uni-lj.si/~arpadb/rnv/antenna-model.pdf#page=2).
For Chu + C, write $A=g/Q$ and $H=KpC$. In frequency-normalized
units let

$$
A_1=A+H,\quad A_2=A_1 H/A,\quad \ell=A/A_1^2,\quad R=Q\ell.
$$

Putting the two terms over a common denominator gives

$$
Y=\left[\frac1{uA_1}
 +\frac1{1/R+1/(u\ell)+u A_2}\right]^{-1}.
$$

This is a single series capacitor followed by a parallel R, L and C.
The external shunt has disappeared while the entire complex response
is unchanged. The [identity test](test_circuit.py) covers both wings
and resonance. The fitted resistor inside this circuit differs from
the real part of the total input impedance.

## What can dispersion test?

A [passive one-port admittance](https://portal.research.lu.se/files/96358635/Gustafsson2010_SumRuleAntenna.pdf#page=3)
is positive real. The [positive measure representation](https://doi.org/10.1088/1751-8113/44/14/145205)
gives the following boundary relation in our sign convention. On a
band $[a,b]$ with continuous G and no hidden lossless poles, define

$$
D(x)=\frac{B(x)}x-\frac{2}{\pi}\operatorname{PV}
 \int_a^b \frac{G(t)}{t^2-x^2}\,dt
 = c_\infty-\frac{d_0}{x^2}
 +\frac{2}{\pi}\int_{(0,a)\cup(b,\infty)}\frac{d\mu(t)}{t^2-x^2}.
$$

The constants and spectral measure are nonnegative. The outside
integral includes possible discrete lines. Each term on the right
is nondecreasing in $x^2$ inside the band. This necessary condition
leaves both tails free. We never set unmeasured G to zero.

Use the first and last G positions as the band endpoints. At each
B position between 0.37 and 0.49, [integrate](dispersion.py) the
piecewise linear or shape-preserving cubic interpolant of G exactly
by polynomial division, combining logs at shared knots. For fixed x
and fixed G interpolation, the minimum uniform adjustment to B for
nondecreasing D is

$$
\max_{i<j}\frac{[D(x_i)-D(x_j)]_+}{1/x_i+1/x_j}.
$$

Indeed the resulting intervals must admit ordered representatives.
Every earlier lower endpoint must lie below each later upper endpoint.
Taking the running maximum of lower endpoints suffices.

| Marker grid | Graph, mS | Simulated sheet, mS | Known Chu + C, mS |
| --- | ---: | ---: | ---: |
| Burke | 0.753 / 0.751 | 0.666 / 0.346 | 0.275 / 0.123 |
| Miller and Burke | 1.004 / 1.001 | 0.711 / 0.378 | 0.272 / 0.128 |
| Jiao | 0.941 / 1.047 | 2.093 / 1.508 | 0.290 / 0.455 |

Each pair uses linear then cubic interpolation at the plotted
coordinates, without moving G or x inside their reading allowances.
The exact circuit uses $(p,g,Q,C)=(0.43,16,7,0.2)$. With 321 equally
spaced G samples in the same band both controls give zero adjustment
at the same B positions. Even a known positive-real curve fails this
test on sparse samples. The numbers quantify interpolation sensitivity.

## Can one response meet all the boxes?

This post hoc test checks existence, without holding out any points.
The [axis comparison](axis.py) first finds the longest order-preserving
matches of overlapping vertical intervals within G and within B.
For positive x, each matched pair permits a range of common scale
factors from $(x_2-dx_2)/(x_1+dx_1)$ to $(x_2+dx_2)/(x_1-dx_1)$.
Intersect these ranges. The analogous offset range uses differences.

For an explicit example, divide Jiao's x and dx by 1.015. In the
[combined test](combined.json) require horizontal overlap as well.
Match against Burke or, for all four plots, the more extensive
[Peters and Richmond record](../paper/peters_richmond.csv).
Intersect both coordinates of every repeated observation. Retain
unmatched markers. The 73 readings of the first three graphs give
28 boxes. Peters and Richmond brings the counts to 113 and 41.

Use a nonnegative sum of series RLC admittances plus one shunt C.
Each RLC has the same Q and its own peak p. For a constructive
[linear program](witness.py), choose two horizontal positions per
box from its ends and center using the smaller and larger predicted
values from the fitted Chu + C. Use Burke's fit for the joint tests.
Require the response at these positions to bracket some point of
$y\pm t\,dy$. By continuity that suffices for an intersection when
$t\leq1$. For combined readings dy is the half-height *after*
intersection. Minimize $t+0.02(C+\sum_i p_i g_i)$ in the stated
units, with nonnegative t, C at most 2 pF and each g at most 30 mS.
The small penalty discourages large weights. This yields an example
and gives no lower bound on t for other passive networks.

The first [per-graph examples](witnesses.json) use Q = 12 and
p from 0.20 to 0.90 every 0.005. After exploratory trials, constrain
slope signs every 0.001 from 0.24 to 0.59 to favor one G peak and
one B maximum and minimum. Require the slope to turn near these
extrema. The three-graph combinations work with Jiao factors 1.010,
1.015 and 1.018. Peters and Richmond alone uses 99.56% of dy.

| Four plots at 1.015 | Q = 12 | Q = 16 | Q = 20 |
| --- | ---: | ---: | ---: |
| Original mode range and central shape check | 1.442 | 1.204 | 1.096 |
| Same modes, shape check on 0.10–0.75 | — | 1.210 | 1.103 |
| Add possible modes at 0.05 and 1.5, wider shape check | 0.741 | 0.293 | 0.204 |

Entries are sufficient values of t. The [initial misses](extension.json)
show how the allowable frequencies affect this construction.
The [last family](tails.json) adds two possible spectral terms as a
test of tail sensitivity. Only the low one receives nonzero weight.
Its 2.31 mS peak near 74 MHz in the Q = 12 example is hypothetical.
An unexplained mode that low would need separate physical evidence.
There is no claim these networks represent the same conductor or feed.

The [direct replay](check.py) checks interval overlap and inspects
derivatives at 2,049 positions. The successful Q = 12 four-plot
example has three small G reversals outside the central region.
The largest detected ripple is 0.00000843 mS near x = 0.205.
Shape constraints on a finite grid do not certify global monotonicity.

## Reproduce

Use Python from the source checkout. Replay the coordinates and all
saved passive networks with the standard library.

~~~sh
python -S -m experiments.lab.causality.axis
python -S -m experiments.lab.causality.check
~~~

The numerical regeneration uses NumPy and SciPy. Run in order.
Adding the write flag replaces the corresponding saved tables.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.lab.causality.test_circuit
python -m experiments.lab.causality.dispersion
python -m experiments.lab.causality.study --write
python -m experiments.lab.causality.study --controls --write
python -m experiments.lab.causality.study --effects --write
python -m experiments.lab.causality.witness --write
python -m experiments.lab.causality.witness --combined --write
python -m experiments.lab.causality.witness --extension --write
python -m experiments.lab.causality.witness --tails --write
~~~
