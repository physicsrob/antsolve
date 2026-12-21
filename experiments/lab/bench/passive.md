# Could one missing feed network explain all five readings?

A change in reference plane rotates the reflection coefficient. A
matching network can also change its magnitude. Allow **any fixed
passive linear two-port** between our predicted termination and the
observer. Can it bring all five readings into their plotted ranges?

Two pairs of antenna lengths rule out that explanation for each of
the 13 sets of predictions examined here. The margins are small.
This is a diagnostic after the [original comparison](README.md).
The graph ranges allow for tracing the curves. Laboratory uncertainty
is unknown.

## Why this test works

[Iizuka and King, section 2 and figures 1 and 2](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=2)
vary antenna length at a fixed 833.33 MHz. This matters. The same
network applies to every reading if nothing in the fixture changes.
A frequency sweep would allow a different network at each frequency.

Imagine two terminations. One number measures how well a passive
network can tell them apart. For reflection coefficients $u,v$ it is

$$
d(u,v)=\frac{|u-v|}{|1-\bar u v|}.
$$

This is also the reflection magnitude seen for one termination after
a lossless network matches the other. At the same real reference
impedance one can use the measured admittances or impedances directly,

$$
d=\frac{|Y_1-Y_2|}{|Y_1+\overline{Y_2}|}
=\frac{|Z_1-Z_2|}{|Z_1+\overline{Z_2}|}.
$$

For a load reflection $u$, eliminating the outgoing wave at the load
port gives $T(u)=S_{11}+S_{12}S_{21}u/(1-S_{22}u)$. Passivity keeps
$T$ within the unit disk for every passive load. The
[Schwarz–Pick inequality](https://math.vanderbilt.edu/zhengd/PAMS2004.pdf#page=2)
then gives $d(T(u),T(v))\le d(u,v)$. Equivalently, first map $v$ to
zero, apply the network, then map $T(v)$ to zero. The resulting map
of the disk fixes zero, so Schwarz's lemma bounds the magnitude of
its output by the magnitude of its input. The case of total isolation
gives a constant output.

## Test pairs before choosing a circuit

For each pair we took the largest separation from the nominal prediction,
eight changes to the solve or physical model, and four changes to the
wave estimate or plane. Each comparison uses the same variant on both
lengths. The right-hand columns give the *smallest* separations
consistent with the traced rectangles on each graph.

| Electrical half lengths in radians | Largest prediction | Figure 1, admittance | Figure 2, impedance |
| --- | ---: | ---: | ---: |
| 1 and 1.5 | 0.90962 | 0.93181 | 0.88545 |
| **1 and 2** | **0.93817** | **0.94150** | **0.94101** |
| **1 and 2.5** | **0.94013** | **0.94291** | **0.94856** |
| 1 and 3 | 0.93129 | 0.92993 | 0.94034 |

For positive real parts $x,y$, the minimum uses the smallest possible
gap $g$ between the imaginary intervals. The squared separation is
$((x-y)^2+g^2)/((x+y)^2+g^2)$. At fixed $x$ its minimum lies at
$y=\sqrt{x^2+g^2}$ clipped to the allowed interval. Unless the
rectangles overlap, a minimum lies on an edge. The
[reader](passive.py) checks all four edges and all ten pairs.

The two figures show the same experiment. Both put the lengths 1 and
2.5 farther apart than any of the predictions. The same holds for 1
and 2. All four rows involve the shortest antenna, making it a good
place to repeat the measurement with known joint geometry. A
length-dependent interaction between feeder and antenna can change
the loads themselves. A calibration error or an inverse correction
need not be a passive network in the direction tested.

## Does this settle the 0.05 engineering target?

Only on the central readings of the first plot. For 1 and 1.5 radians
at least one reflection must miss its central value by **0.05729** or
more. Across all ten pairs on the impedance plot the strongest such
bound is just **0.03386**. The two-point argument alone cannot decide
whether a common passive network can meet 0.05 on that plot.

For a trial error $e$, the second reading may move anywhere in the
ordinary disk of radius $e$ about $b$. Convert its two radial endpoints
to hyperbolic coordinates $\operatorname{atanh}(|b|\pm e)$. Their
midpoint and half difference give the hyperbolic centre and radius
along that diameter. Increase the radius by
$\operatorname{atanh}(d_{max})$, convert the disk back and test for
intersection with the first reading's error disk. Bisection gives
the smallest common error allowed by the pair. The second disk must
be inside the unit disk, which holds here.

These bounds leave the original scores unchanged. The variation
between the plots exceeds some of the margins. A new test should
retain the raw complex wave readings at each length and repeat at
least the shortest case after rebuilding the junction.

```sh
python -B -S -m experiments.lab.bench.passive
python -B -S -m unittest experiments.lab.bench.test_passive
```
