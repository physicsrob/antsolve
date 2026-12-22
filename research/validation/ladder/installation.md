# Insulated doublet beside a wall above soil

At 7.1 MHz, compare a copper doublet with equal arms to one with
9 m and 11 m arms. The jacketed feed wires run 50 mm apart from
1 to 15 m above lossy soil. Place a 1.2 × 2.4 m dielectric panel,
150 mm thick with relative permittivity $4-j0.2$, beside the line. The
clearance from the nearest jacket is 199.5 mm. Use the same 1 V
peak drive before and after installing the panel.

Antsolve solves for currents on circular metal surfaces and for
polarization in the coating, with a triangular boundary mesh for
the panel. A second calculation uses a centreline current, a
quasistatic treatment of the coating, cubic cells throughout
the panel and a separate ground integral. Both calculations
include multiple scattering between the feeder, panel and soil.
**This is a numerical comparison.** We have no measurements for
this assembly.

## Results at fixed drive

Use the complex metal currents at 25 cuts from 2 to 14 m high.
Orient both wires upward. The half-sum is common current per wire
C. The half-difference is differential current D. The wall effect
is ΔC = C with panel − C without panel at each cut. The two middle
columns give the spatial RMS of each profile of peak phasors in
**µA per volt**. The last column gives the RMS of the **complex
difference** divided by the RMS of the second calculation.

| Arm reaches | Quantity | Antsolve | Centreline + volume | Relative difference |
|---|---|---:|---:|---:|
| 10 m, 10 m | C without panel | < 0.0001 | < 0.0001 | Symmetry |
| | C with panel | 2.4454 | 2.4431 | 0.1195% |
| | **ΔC** | **2.4454** | **2.4431** | **0.1195%** |
| | D without panel | 1614.71 | 1614.21 | 0.0398% |
| | D with panel | 1614.83 | 1614.33 | 0.0398% |
| 9 m, 11 m | C without panel | 372.771 | 372.704 | 0.0233% |
| | C with panel | 368.466 | 368.399 | 0.0236% |
| | **ΔC** | **4.7011** | **4.7005** | **0.0574%** |
| | D without panel | 1617.77 | 1617.30 | 0.0370% |
| | D with panel | 1617.53 | 1617.07 | 0.0371% |

With unequal arms, the common current is already large before
installing the panel. At 8 m Antsolve gives $-21.702+j411.221$ µA/V
without the panel and $-20.596+j407.225$ µA/V with it. Subtracting
produces $1.106-j3.996$ µA/V at that cut. Subtracting magnitudes
or RMS values would lose the phase information.

## Dependence on resolution

The wall contribution ΔC changes by less than 0.15% over the
25-cut profile under each of the following refinements.

| Change | Equal arms | Unequal arms |
|---|---:|---:|
| Guide to refined Antsolve mesh | 0.126% | 0.133% |
| Coarser to finer centreline | 0.074% | 0.144% |
| Six to eight cells through panel | 0.148% | 0.062% |

All primary comparisons meet the [original numerical targets](installation-method.md#test-fixed-before-the-line-and-surface-profiles).
The largest change in D under these refinements is 0.0572%.
Raising quadrature and interpolation orders in the second
calculation changes equal-arm ΔC by 0.00026%. An additional check
on the much smaller *change* in D gives 0.166 µA/V with 0.464%
difference between methods on equal arms and 1.686 µA/V with
0.076% difference on unequal arms.

### Single heights near the panel

In the primary comparison, the largest pointwise differences in ΔC
were at z = 4 m, just above the top of the panel. The differences
were **2.44%** (8.11 nA/V) on equal arms and **2.20%** (11.84 nA/V)
on unequal arms. The largest pointwise change on refining the Antsolve
mesh was 3.90% on equal arms and 5.06% on unequal arms.

In a follow-up we split only the straight wire panels near the
wall. We kept the bridge, arms, coating and soil fixed. We left
each panel model unchanged, using the original guide mesh for
Antsolve's wall and the finer volume grid for the line calculation.
Each new wire mesh had its own run without the wall.

| Arm reaches | Wire resolution | Profile difference in ΔC | Worst single cut |
|---|---|---:|---:|
| 10 m, 10 m | Guide tube and fine centreline | 0.095% | 1.96% at 3 m |
| | Extra wire panels by wall | 0.098% | 0.16% at 4 m |
| 9 m, 11 m | Guide tube and fine centreline | 0.100% | 4.75% at 2.5 m |
| | Extra wire panels by wall | 0.027% | 0.43% at 3.5 m |

For example, at z = 2.5 m the unequal-arm guide mesh gave
$216.33-j124.66$ nA/V and the second calculation gave
$217.54-j113.08$ nA/V. With the local subdivisions the two values
were $217.45-j113.30$ and $217.37-j114.00$ nA/V. The two methods
are much closer at that cut. The sampled profile already agreed
well before subdivision. Agreement at these heights cannot exclude
a larger difference between them.

## Resolution of small common currents on equal arms

At 8 m, the refined tube model with the panel gives
$-0.44254+j2.13971$ µA/V per wire. The second calculation gives
$-0.44191+j2.13769$ µA/V.

The two large phasors nearly cancel. Suppose each leg had a complex error bounded
by a fraction $e$ of that leg's magnitude. The largest possible
relative error in the sum would be

$$
e\,\frac{|I_1|+|I_2|}{|I_1+I_2|}.
$$

At 8 m this multiplier is **629**. At 2.5 m it reaches **6440**.
An independent 0.1% error on each leg could therefore swamp the
common current at the latter height. This does not predict the
actual errors. The solves preserve much of the symmetry, so errors
on the two legs can cancel. It explains why checking the larger
differential current alone tells us little about common current.

Representing the panel with the permittivity of air in Antsolve gives
a peak spurious signal of **6.33 nA/V** and a norm 0.164% of the
actual guide-panel result. That is comparable with the separation
between the methods. It gives a scale for numerical leakage in this
mesh. It gives no rigorous upper bound, and we subtract none of it.

With the same metal bridge and only the central 20 mm driven,
Antsolve's common profile changes 0.00342% on the guide mesh. The line
calculation changes 0.00344%. These ideal drives omit any current
return through a feed enclosure or cable.

## Numerical controls

All 37 archived states have nonnegative dissipation. The largest
relative power imbalance is 8.8 × 10⁻¹⁰ and the largest relative
linear residual is 4.3 × 10⁻¹¹. The largest common current
without the panel on equal arms is below 2.7 × 10⁻¹⁵ A/V.

The largest rotation and polarity discrepancy is 1.22 × 10⁻¹⁵ A/V.
Interchanging the bridge and a distributed test field whose response
is the mean C from 6.74 to 9.26 m reproduces that current to
1.08 × 10⁻¹⁵ A/V. The [four reciprocal checks](transfer.csv) include
each control geometry with and without the wall.

These results apply to the specified line, coating, panel, soil
and drive. Changing the spacing, bringing a wall much closer or
adding a return path changes the problem. For another installation,
keep the physical drive fixed, resolve the wire sections next to
nearby material and check the complex change of interest directly.

[Geometry, comparison protocol, equations and replay](installation-method.md)
and [all 25 signed cuts per solve](profiles.csv) are available.
