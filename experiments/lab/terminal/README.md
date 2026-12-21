# Can a simple error at the feed explain both sides of resonance?

**Even with an adjustable length scale, a series resistance, a series
inductance and a shunt capacitance, seven readings rule out the whole
tested range.** This is a result about a particular circuit attached to
a particular antenna model. The [old graphs](../paper/README.md) carry
no instrument error bars. The extra disagreement needed to make this
circuit fit is small.

## First fit one side and predict the other

In the [planned diagnostic](protocol.md), take the original
[finite-jacket calculation](../delta/README.md) with radii 0.315 and
1.850 mm. For each printing, fit the centres of the points between
$x=L/\lambda=0.30$ and 0.45. Predict the rest up to 0.59. Leave $G$
and $B$ at their own plotted frequencies. The 1982 graph became
available later and gets its own row. All four represent the same
historical experiment.

| Plot | Scale | Series Ω | Shunt pF | Held-out RMS, G / B (mS) | Held-out misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Burke 1989 | 0.9803 | 4.98 | 0.029 | 0.65 / 0.64 | 4 |
| Miller and Burke 1991 | 0.9808 | 4.52 | 0.040 | 0.51 / 0.66 | 3 |
| Jiao et al. 2001 | 0.9655 | 5.27 | 0.025 | 0.46 / 0.57 | 6 |
| Peters and Richmond 1982 | 0.9854 | 5.55 | 0.078 | 0.50 / 0.48 | 2 |

The fitted series inductance is at its zero bound in each row.
These are solutions of a diagnostic least-squares problem. The
resistance is much larger than [the calculated change from copper](../resistance/README.md)
of 0.40 Ω. The fitted scale changes between printings. Interpreting the
parameters literally would attribute different sizes to one specimen.

[All 60 fits and controls](scores.csv) include unchanged predictions,
nested series and shunt combinations and signed reference-plane
shifts on four line impedances with and without a size change.
We count a miss only after sampling 257 points over the horizontal
reading interval and allowing the listed vertical error plus 0.05 mS.
The fit uses the centre ordinates throughout. The next test removes the
dependence on a particular residual weighting, optimizer and sampling
of each horizontal interval.

## Can *any* settings work?

Use the original authors' [inch dimensions](../eight/README.md) for
this separate, retrospective test. Let $Z$ in ohms be the complex
impedance interpolated from the unadjusted Maxwell calculations at
$x$. At each possible reading location $u$ consider

$$
Y_{\rm mS}(u) = \frac{1000}{Z(su)+R+i\omega L} + i\omega C .
$$

Here $\omega=2\pi f$ in radians per ns for the plotted frequency.
Allow $0.9\leq s\leq1.1$, $0\leq R\leq25$ Ω, $0\leq L\leq10$ nH
and $0\leq C\leq2$ pF. The scale changes all antenna dimensions.
The parasitics stay fixed. Give each symbol its entire independent
horizontal and vertical reading interval. Then add the same extra
vertical tolerance in mS to every point.

* At **0.100 mS** extra, $G$ at 0.45500 and $B$ at 0.30463, 0.40691,
  0.45633 and 0.47604 suffice to exclude every setting.
* At **0.125 mS** extra the same points plus $G$ at 0.41672 and $B$ at
  0.42909 suffice. This already exceeds the 0.05 mS numerical allowance.
* At **0.147 mS** extra we can reach all 25 boxes from 0.30 to 0.59.
  One example is $s=0.982179618$, $R=5.7981515$ Ω, $L=0$ and
  $C=0.12355998$ pF. [The code](bounds.py) includes each chosen
  horizontal position and verifies the readings by substitution.

These are bounds on the interpolated model. Each point gets its own
freedom within the ink, a generous choice. Several move all the way
to one edge. The result gives no probability of measurement or
calibration error. The discrepancy could also come from effects outside
this family, including a [finite screen](../screen/README.md) or a
different launch. [More flexible passive models](../causality/README.md)
show why the available readings cannot identify a unique physical source.

## How the exclusion works

The real and imaginary parts of the interpolated $Z$ both increase
throughout the tested range. Check the minimum of each piecewise
quadratic derivative. Over one small rectangle in $(s,R,L)$ and one
horizontal reading interval, the end values therefore enclose the
real and imaginary parts of the total series impedance $r+it$.

Over that impedance rectangle, extrema of $1000r/(r^2+t^2)$ can occur
on the edges, at $t=0$ or at $r=|t|$. For $-1000t/(r^2+t^2)$ the
corresponding stationary points on the edges have $t=\pm r$. These
bounds either exclude a conductance reading or give a necessary
interval of $C$ for each susceptance reading. Intersect those intervals
across the graph. If no common capacitance survives, discard the whole
parameter rectangle. Otherwise split the rectangle and repeat. The
code subdivides the horizontal interval as well, enclosing the union
of admissible $C$ intervals for the pieces.

The arithmetic uses double precision with a small outward guard.
This is a numerical enclosure with graph allowances, without a claim
of formally rounded interval arithmetic. A depth or work limit can
only give an inconclusive result. Tests exercise the extrema and make
sure exact synthetic readings keep a possible solution.

## Replay

From the repository root, use the research environment for the first
command. It checks the saved scores and recovery of known parameters on
synthetic data. The other two commands need only the standard library.

```sh
python -m experiments.lab.terminal.study
python -S -m experiments.lab.terminal.bounds
python -S -m unittest experiments.lab.terminal.test_bounds
```
