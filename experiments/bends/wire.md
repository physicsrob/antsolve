# What changes when a wire follows the bend?

For the rounded doublet, refining the straight sections changed impedance by **10.79% with center testing and 0.351% with Galerkin testing**. Both calculations used the [same reduced kernel and NEC current functions](../galerkin/methods.md#what-was-solved). Integrating the tests helps here. Short chords still create a failure that is almost invisible at the port.

These are independent wire controls for comparison with the conducting surface. They retain a single longitudinal current per wire cross section, a softened interaction distance and the NEC tip condition. Neither calculation resolves current redistribution around a conductor. Center testing uses accurate integrals, so the results here are separate from a historical deck run.

## Matched physical geometry

Use 1 mm wire radius, perfect conductivity, free space and 1 V peak uniformly applied along a continuous straight interval. Replace each corner with equal-angle chords of a quarter circle tangent to the adjacent straight spans. The endpoints of the antenna and drive remain fixed as the radius changes. A turn of radius $R$ with $n$ chords has length $2nR\sin(\pi/(4n))$. Increasing the chord count changes the polygon as well as the current approximation.

* The [bend](../../benchmarks/models/bend.nec) runs from $z=-0.25$ m toward the origin and out to $x=+0.25$ m at 299.792458 MHz. Here the drive runs from $z=-50$ to $-25$ mm, one original interval back from the corner. Even a 20 mm fillet leaves the entire drive straight.
* The [doublet](../../compatibility/validation/ladder.py) runs from $(-10,-0.025,15)$ m through the left arm and down to the bottom bridge. It continues up to the right arm and $(10,0.025,15)$ m. The uprights are at $x=0$, $y=\pm25$ mm. Round the two bottom corners at $z=1$ m with fixed 5 mm radii. The bridge drive runs from $y=-20$ to $+20$ mm at 7.1 MHz. The two upper radii change together.

Both fixtures use a nominal 10 mm bend radius, apart from the fixed lower pair. These dimensions and sources differ from the earlier sharp-corner controls. The comparisons below use the same source on every mesh for each fixture.

## Which cuts matter?

The baseline has four chords per turn and three equal drive pieces. For passive factor $q$, the bend has $8q$ straight pieces before the drive, $q$ between drive and bend and $10q$ after the bend. The doublet has $5q$ pieces per arm and $7q$ per upright. All straight spans use uniform spacing in this table.

| Fixture and test | Impedance, $q=1$ to 8 | Complex field at 90° | Complex field at 45° | Impedance slope | Impedance, drive 1 to 12 at $q=4$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bend, center | 12.48% | 12.12% | 11.93% | 10.48% | 13.35% |
| Bend, Galerkin | 3.67% | 3.56% | 3.63% | 0.241% | 0.00166% |
| Doublet, center | 10.79% | 3.07% | 3.10% | 34.48% | 13.47% |
| Doublet, Galerkin | 0.351% | 0.139% | 0.125% | 0.548% | 0.000651% |

Changes are magnitudes of complex differences divided by the larger magnitude. For the fields use both complex transverse components of $r e^{jkr} E$ in volts and their Euclidean norm. The directions $(\theta,\phi)$ are $(90°,90°)$ and $(45°,0°)$. Impedance and input power use the [voltage-weighted mean current](../galerkin/methods.md#measurement-and-uncertainty).

The local split replaces only the straight interval adjacent to a selected feature. Starting there, the lengths are proportional to $1,2,4,\dots,2^{d-1}$, where $d=\lceil\log_2(C/q)\rceil$ with $C=20$ on the bend and $400$ on the doublet. For $q=1$ this puts the first doublet cut about 3.9 mm from the tangent point. The arc itself stays unchanged.

| Doublet, $q=1$ | Segments | Center, excess radiated power | Galerkin, impedance (Ω) |
| --- | ---: | ---: | ---: |
| Uniform | 43 | +48.65% | 359.928 − j937.166 |
| Upper turns only | 75 | +0.63% | 359.895 − j937.213 |
| Lower turns only | 59 | +41.99% | 359.919 − j937.157 |
| Both sets of turns | 91 | −3.88% | 359.887 − j937.204 |
| Both sets and tips | 107 | −3.85% | 357.696 − j932.656 |

The upper cuts have a large effect on the center test's power balance. The split at the tips has a larger effect on Galerkin impedance than either split at the turns. This experiment adds different numbers of unknowns. A small global power discrepancy alone cannot identify an accurate model.

## Radius sweep for the surface comparison

Use Galerkin with $q=4$, split tips on the bend and all selected features on the doublet. Split the drive into six parts, use eight chords per bottom turn and compare eight to sixteen chords at each other turn. Each impedance below uses sixteen. The adjacent column shows the magnitude of the change from eight on the same physical radius.

| Radius | Bend (Ω) | Change (Ω) | Doublet (Ω) | Change (Ω) |
| --- | ---: | ---: | ---: | ---: |
| 2 mm | 47.768 + j19.610 | 0.0022 | 357.356 − j932.180 | 0.00053 |
| 5 mm | 47.734 + j19.007 | 0.0111 | 357.440 − j932.297 | 0.00262 |
| 10 mm | 47.649 + j17.402 | 0.0318 | 357.661 − j932.608 | 0.00756 |
| 20 mm | 47.434 + j13.070 | 0.0823 | 358.258 − j933.455 | 0.01963 |

On the 10 mm case, moving to $q=8$ also changes the depth of the local splits. The resulting impedances are 47.639 + j17.345 Ω and 357.661 − j932.609 Ω. Relative changes are 0.116% and 0.000046%. The larger change across the two field directions was 0.114% and 0.000021%, respectively. These are empirical spreads. Several chord lengths are smaller than the wire radius, especially on the 2 mm bend. The extra precision in the raw data is for comparing discretizations.

For each slope, extend both arms by the **same** distance $h$ from their nominal tip coordinates. Keep the turn radii, drive and cut counts fixed. Compute $[Z(+h)-Z(-h)]/(2h)$ per metre of extension of each arm. On the bend $h$ is 0.25 and 0.125 mm. On the doublet it is 10 and 5 mm. The first table uses the smaller step on the uniform meshes. The refined 10 mm cases give the following checks.

| Refined fixture | Slope at $q=4$, smaller step (Ω/m) | Change halving the step | Change from $q=4$ to 8 |
| --- | ---: | ---: | ---: |
| Bend | 655.994 + j3828.903 | 0.000086% | 0.00571% |
| Doublet | −366.338 + j758.541 | 0.00338% | 0.000067% |

## When the port conceals failure

Follow the 2 mm bend down to 0.079 mm chord lengths. This stress test uses the uniform $q=4$ baseline and three drive pieces. The peak and largest complex step below sample the current at each chord midpoint and between successive midpoints on the bend.

| Chords | Impedance (Ω) | Peak (mA) | Largest step (mA) | Matrix condition number |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 47.59756 + j18.62711 | 20.24 | 0.053 | $4.1\times10^5$ |
| 24 | 47.59759 + j18.62752 | 20.60 | 1.79 | $9.1\times10^8$ |
| 32 | 47.59760 + j18.62766 | 44.20 | 64.28 | $2.1\times10^{12}$ |
| 40 | 47.59760 + j18.62773 | 319.65 | 600.04 | $9.6\times10^{13}$ |

The impedance changes by only 0.0012% from 16 to 40 chords. Radiated and accepted power agree within 8 parts per million. Increasing the observer and source Gauss orders from 12 and 8 to 18 and 12 at 40 chords moves the peak to **472 mA**. The residual of the linear system stays below $3\times10^{-13}$. These stress values are highly sensitive to numerical perturbations. For the ten order pairs with at most sixteen upper chords across both fixtures, the largest impedance change was below $1.3\times10^{-7}$ Ω.

## Reproduce

From the repository root, use a CPU Python environment with NumPy and PyTorch.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.bends.wire "$out"
python -m unittest experiments.bends.test_wire
```

[Wire controls](evidence/wire.csv) include 158 calculations with signed complex fields, sphere power at two integration orders, peak center and endpoint currents, current statistics on the first arc and matrix diagnostics. For one chord the adjacent-step column is zero by convention. [Slopes](evidence/wire_slopes.csv) include both impedances for each of 48 finite differences. The [tests](test_wire.py) directly integrate the line currents at both directions and check drive positions, path lengths, the saved slope arithmetic and the stress case.
