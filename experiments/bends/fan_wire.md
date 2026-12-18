# Wire controls at the fan junctions

**Both tests conserve current at the nodes. They disagree on power and on sensitivity to the cuts.** At level 2 with graded arms, splitting each passive 5 mm end of the bridge into eight segments instead of one changed impedance by 14.63 Ω with center testing and 0.00072 Ω with Galerkin testing. Splitting only the 10 mm driven span from one to eight changed it by 15.28 Ω and 0.00178 Ω, respectively.

[The calculation](fan_wire.py) reads [fan_60.nec](../../benchmarks/models/fan_60.nec) and preserves its axes, four tips, 0.5 mm radius, free space and 299.792458 MHz frequency. Like the [triangular fan](facets.md), we drive only the center 10 mm of the original 20 mm bridge, uniformly toward +x with 1 V peak. We use the [reduced wire equation and NEC current functions](../galerkin/methods.md#what-was-solved) with accurate point or integrated testing. The port current is the driven mean. Each wire junction is a point. The physical seams on the polygonal surface occupy different locations, so currents there are a separate observable.

## Varying the mesh

Each level $q$ gives $11q$ segments per horizontal arm, $7q$ per elevated arm and normally $2q$ per bridge span, totaling $42q$. In the bridge checks above, keep four segments on each unchanged span.

* **Uniform** spacing covers each entire arm.
* **Collar** uses $q$ segments on the first 1.5 mm at each joint and equal cuts on the remaining arm length.
* **Graded** keeps the collar and moves the remaining cuts to fractions $\sin^2(\pi i/(2N))$ of the remainder for $N$ segments, matching the ring positions beyond the transition in the triangular fan.

| Level and arm layout | Center Z (Ω) | Galerkin Z (Ω) | Center power excess (%) |
| --- | ---: | ---: | ---: |
| 1 uniform | 93.700 + j45.773 | 80.900 + j43.180 | −13.90 |
| 1 collar | 82.715 + j43.555 | 80.870 + j43.100 | −2.62 |
| 1 graded | 80.625 + j44.852 | 81.254 + j44.019 | +0.81 |
| 4 uniform | 86.273 + j45.217 | 81.274 + j44.070 | −5.69 |
| 4 collar | 82.879 + j44.620 | 81.256 + j44.025 | −2.02 |
| 4 graded | 83.037 + j45.666 | 81.596 + j44.844 | −1.68 |

At level 4 the Galerkin change from collar to graded is still **0.887 Ω**. Every Galerkin row gives $100(P_{\rm rad}/P_{\rm in}-1)$ within 0.00021 percentage points of zero. The shortest graded segment is 0.735 radii long at level 4. These results leave absolute accuracy open.

## Current and field checks

At x = +10 mm evaluate each current at the wire end, positive **away from the joint**. The level 4 graded Galerkin solution gives +8.7416 − j5.9812 mA along +x, +0.6591 + j0.7090 mA on the elevated arm and −9.4007 + j5.2722 mA toward the bridge. Across all 36 solves, either joint's complex current sum is below 2.4 pA. Current conservation is built into the trial functions to numerical precision.

[The table](evidence/fan_wire.csv) records both transverse phasors at (90°, 90°) and (45°, 0°) in volts after removal of spherical spreading and radial phase. Raising integration orders on the graded level 2 and 4 controls changed $Z$ by less than $3\times10^{-10}$ Ω. [The tests](test_fan_wire.py) independently reverse the passive wires and their order to check physical signs.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.bends.fan_wire > /tmp/fan_wire.csv
python -m unittest experiments.bends.test_fan_wire
~~~
