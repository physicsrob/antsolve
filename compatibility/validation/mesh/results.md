# Can a measured violation tell us where to subdivide?

**No single ordering was reliable across these five antennas.** The largest electric-field violation always picked a tip. The largest absolute surface power flow picked the best first split on the doublet and the worst first split on three other antennas. These are separate physical tests. The assumption that the largest residual marks the most useful split is an empirical hypothesis.

## Prospective experiment

The [fixtures](fixtures.py) were fixed in commit `47e9894`, the [two predictions](prediction.md) specified in `085bfb5`, and the [evaluation](protocol.md) in `34828ea`. The original-mesh process committed all [93 group rankings](evidence/predictions.csv) in `e4ca015` before any trial subdivision was evaluated in this experiment. The [evaluator](evaluate.py) has no input for a ranking. The [join](compare.py) matches them by antenna and original group numbers.

We used four existing public [wire examples](../../../benchmarks/models/) and the previously studied [10 cm doublet](../ladder.py). The half-wave dipole, bent dipole, pair of close dipoles and three-element Yagi run at 299.792458 MHz. The doublet has two 10 m arms, two 14 m feeder conductors, 1 m segments and a 10 cm driven span at 7.1 MHz. All use lossless 1 mm radius wires in free space and one 1 V peak source. A group contains one or more spans to preserve symmetry or alignment. Each trial adds the same number of unknowns as its competitors in that row. Every driven span stays intact.

The signed error in percentage points is $100(P_\mathrm{far}/P_\mathrm{in}-1)$. The power input is half the real part of voltage times conjugated center current. The far integral uses both complex polarizations on a sphere. Positive means excess radiation. The columns headed **E** and **flux** give signed errors after the nominated splits. Numbers in parentheses give ranks by absolute error, 1 being best. The two predictors respectively integrate the squared tangential electric field and the absolute normal real Poynting flux over [trimmed side surfaces](prediction.md#sampling-ordering-and-checks). These are open surfaces. Closed boxes provide a separate observation below.

### One group

| Fixture | Choices | Original | E | Flux | Median magnitude | Best magnitude, group |
|---|---:|---:|---:|---:|---:|---:|
| Straight dipole | 10 | −0.079853 | −0.059530 (2) | −5.884821 (10) | 0.081347 | 0.005374, 9 |
| Bend | 19 | −3.658190 | −3.645541 (3) | −6.506944 (19) | 3.658916 | 3.627872, 8 |
| Parallel wires | 10 | −0.084625 | −0.065518 (2) | −0.065518 (2) | 0.085763 | 0.030876, 9 |
| Doublet | 24 | +22.823296 | +22.835138 (24) | +11.578780 (1) | 22.822149 | 11.578780, 1 |
| Yagi | 30 | −0.089652 | −0.065721 (2) | −5.942671 (30) | 0.089631 | 0.011573, 19 |

### Two groups chosen from the original rankings

| Fixture | Choices | Original | E | Flux | Median magnitude | Best magnitude, groups |
|---|---:|---:|---:|---:|---:|---:|
| Straight dipole | 45 | −0.079853 | −5.865654 (37) | −5.983570 (45) | 0.083022 | 0.000755, 2+9 |
| Bend | 171 | −3.658190 | −3.632525 (14) | −7.172489 (171) | 3.660692 | 3.614787, 1+8 |
| Parallel wires | 45 | −0.084625 | −0.064732 (8) | −5.954972 (45) | 0.086995 | 0.019249, 8+9 |
| Doublet | 276 | +22.823296 | +21.704521 (66) | +10.530971 (1) | 22.814997 | 10.530971, 1+24 |
| Yagi | 435 | −0.089652 | −0.069762 (53) | −5.946482 (432) | 0.089712 | 0.003474, 12+19 |

For each nomination the number strictly better is rank minus one. No nomination tied another outcome to six decimal places in percentage points. The [comparison table](evidence/comparisons.csv) records this count, group IDs, changes in absolute error and changes in engineering distances. The [raw table](evidence/outcomes.csv) includes all 1,065 interventions and 20 original and reference solves. The largest observed change from angular order 12 to 24 was below 1.1 × 10⁻¹¹ percentage points in the archive. The largest relative linear-system residual was below 2.81 × 10⁻¹². A tightly solved linear system can describe a poorly balanced antenna.

## What the boxes tell us

For a fixed box around the source, let F be its net outward real power. Exclude the wire cross sections. The two terms below add to the global discrepancy by construction. They can be much larger than their sum. The second term is inferred from far power and F. It includes the doublet junction, so do not add junction power to it.

| Fixture | Original F − input, µW | Original far − F, µW | Far − input, µW | Largest change in either box term, points of input |
|---|---:|---:|---:|---:|
| Straight dipole | +92.882 | −96.447 | −3.565 | 0.00156 |
| Bend | −186.828 | −159.519 | −346.347 | 0.00018 |
| Parallel wires | +34.067 | −35.933 | −1.867 | 0.00141 |
| Doublet | −0.309 | +24.974 | +24.665 | 0.00121 |
| Yagi | +87.615 | −91.759 | −4.145 | 0.00058 |

The last column rounds up the largest absolute change from order 8 to 16 over each original and its single-group trials, normalized by that solve's accepted power. The other columns use order 16. See [regions.csv](evidence/regions.csv) for all 196 measurements and the [nested dipole check](cuts.md) for a case where the location of a box face reverses the apparent benefit of a split. An order comparison is a sensitivity check. Moving the boundary can reveal stronger sampling dependence.

On the initial doublet a separate passive box enclosing both upper junctions emits +30.855 µW. Bisection of the first metre of each arm reduces it to +13.805 µW. Meanwhile the source deficit grows from 0.309 to 0.337 µW and shack impedance moves from 270.38 − j1085.28 Ω to 302.95 − j1091.62 Ω. Splitting the last metre of each feeder instead leaves +29.627 µW at the junction. The [signed work decomposition](theory.md#what-the-integrals-show) helps distinguish these two sides of the bend.

## How steady are the engineering comparisons?

The 2×, 3× and 4× comparisons split every eligible non-source span uniformly, including both passive Yagi centers, with the aligned parallel center held intact. Each cell shows complex impedance distance in Ω and both-polarization complex field distance as a percentage of the second solution's sphere RMS at the same voltage. These are distances between calculations.

| Fixture | Original to 4× | 2× to 3× | 3× to 4× |
|---|---:|---:|---:|
| Straight dipole | 12.650 / 12.55% | 3.400 / 3.16% | 2.122 / 1.91% |
| Bend | 4.818 / 9.30% | 1.279 / 2.36% | 0.863 / 1.56% |
| Parallel wires | 3.509 / 31.11% | 0.862 / 6.15% | 0.450 / 3.05% |
| Doublet | 86.418 / 3.89% | 26.833 / 1.32% | 18.026 / 1.10% |
| Yagi | 8.998 / 16.79% | 2.418 / 4.13% | 1.485 / 2.42% |

The reference sequences still move. The dipole's 4× comparison radiates only 89.81% of accepted power. A closer match to it can mean worse power balance. With a [different numerical drive over the same width](drive.md#impedance-field-transfer-and-pattern-shape), the apparent advantage can even reverse. A physical reference for impedance and fields remains open.
