# Why did two feeder calculations differ by several ohms?

**Most of the reactance gap follows from how a circular wire is represented.** In the [triangular calculation](triangles.md#the-complete-doublet) the vertices sit on a circle of radius 1 mm, with flat faces between them. At sixteen sides the polygon's electrostatic radius is 0.98775 mm. That difference of just 12.25 µm matters along a closely coupled 14 m feeder.

The [protocol](protocol.md#what-could-explain-the-absolute-offset-on-the-triangulated-feeder) predicted a reduction of at least 75% in the absolute reactance difference when matching the two-dimensional logarithmic capacity. In [both directions](evidence/radius.csv) it fell by **95–96%** at 8, 12 and 16 sides. This tests the sensitivity to the metal we chose. It does not establish which finite approximation is closest to an actual round antenna.

## Change one radius at a time

At level 2 keep the drive, centerline, 196 axial intervals, free space and all angular settings fixed. Solve the smooth circular surface at order 2 and the entire triangular edge problem with no angular restriction. The differences in this radius comparison are **polygon minus circle**. The first comparison gives the circumradius and the smooth radius the same numerical value of 1 mm. The next two use a geometric prediction from the cross-section alone.

| Arms and sides | Original ΔX (Ω) | Smaller circular radius (mm) | New ΔX (Ω) | Larger vertex radius (mm) | Reverse ΔX (Ω) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 m / 10 m, 8 | −14.44964 | 0.953506 | −0.69932 | 1.048762 | −0.69954 |
| 10 m / 10 m, 12 | −6.52688 | 0.978590 | −0.27328 | 1.021878 | −0.27315 |
| 10 m / 10 m, 16 | −3.71555 | 0.987751 | −0.15357 | 1.012401 | −0.15346 |
| 9 m / 11 m, 12 | −7.63879 | 0.978590 | −0.32309 | 1.021878 | −0.32288 |

First reduce only the smooth radius. Then restore the original smooth wire and enlarge the polygon instead. The remaining reactance differences from these two interventions agree to 0.00023 Ω. The signed **resistance** differences for 16 sides are +0.18435 Ω originally, +0.04426 Ω for the smaller circle and +0.04435 Ω for the larger polygon. No port value entered the choice of dimensions. The radius changes on the entire path, including the arms, source and turns. This comparison alone cannot isolate the contribution from the paired spans.

The 16-sided correction **from allowing angular current** was +0.09761 Ω in reactance. Even the remaining 0.15 Ω absolute discrepancy here is larger than that. Measure the angular correction by subtraction on exactly the same metal.

## Four definitions of radius

For a long isolated conductor, the transverse electrostatic potential outside its cross-section is logarithmic at large distance. The constant in that asymptote defines a length, the **logarithmic capacity**. A circle's capacity equals its radius. This two-dimensional approximation is relevant on long thin spans. Bends, joints, ends and the near field of the other conductor have no exact reduction to a single radius.

Let the polygon have $n$ equal sides, circumradius 1 and edge length $d=2\sin(\pi/n)$. From [Grandcolas, proposition 2.2](https://doi.org/10.1017/S0004972700018487), its capacity is

$$
c_n=\frac{d}{4\pi}\frac{\Gamma(1/n)^2}{\Gamma(2/n)}.
$$

[The test](test_results.py) also integrates the modulus of the exterior Schwarz–Christoffel derivative at unit capacity around one side to check the scale. The other controls are circles of equal perimeter, circles of equal area and the geometric mean distance between two independently drawn points uniform in perimeter. The last corresponds to averaging the static log kernel with constant charge density instead of the equilibrium distribution. [The calculation](radius.py) integrates the common-edge logarithm analytically and separates the corner term for adjacent edges.

| Rule | Ratio to circumradius | ΔX at 8 sides (Ω) | ΔX at 12 sides (Ω) | ΔX at 16 sides (Ω) | ΔX at 12 sides, unequal arms (Ω) |
| --- | --- | ---: | ---: | ---: | ---: |
| Equal perimeter | $\sin(\pi/n)/(\pi/n)$ | −6.9849 | −3.2179 | −1.8559 | −3.7675 |
| Equal area | $\sqrt{\sin(2\pi/n)/(2\pi/n)}$ | +0.7128 | +0.1359 | +0.0177 | +0.1555 |
| Uniform charge | $\exp\langle\log R\rangle$ | −0.1365 | −0.0972 | −0.0770 | −0.1172 |
| Equilibrium charge | $c_n$ | −0.6993 | −0.2733 | −0.1536 | −0.3231 |

Here $R$ is the distance in units of circumradius. The uniform-charge choice leaves the smallest reactance difference on the two 12-sided cases. Equal area leaves the smallest at 16 sides. The ranking can depend on residual errors in the current basis. The evidence supports controlling cross-section geometry in validation. It gives no universal prescription for changing a user's radius.

## Subdivide the same flat faces

We next [predicted](protocol.md#hold-the-metal-fixed) that the larger change in reactance would occur when going from two to three strips per face. The reasoning was electrostatic. On a perfectly symmetric octagon two equal halves of each side must have the same integrated equilibrium charge. Three strips can separate the middle from the two corners. The three-dimensional calculation contradicts that prediction on both axial grids.

[The control](strips.py) divides each edge of a unit octagon into $p$ intervals. It holds charge density constant within each interval and finds charge fractions $w_j$ that give the same average potential in every interval. The weights sum to one on each side, and each side gets one eighth of the charge. Write $L_{ij}$ for the mean log distance from interval $i$ on side zero to interval $j$, averaged over the eight copies of $j$ around the polygon. Solve

$$
Lw=\ell\mathbf 1,\qquad \mathbf 1^T w=1.
$$

The predicted radius is $e^\ell$ in units of circumradius. It equals 0.95164744 for both one and two intervals and increases to 0.95255999 for three, with charge fractions 0.3660, 0.2680, 0.3660. A new smooth-sheet solve at each radius converts this static prediction to a change in impedance. For comparison, [the full triangle solve](faceted_line.py) retains the original 1 mm vertex radius and inserts vertices along each **straight edge**. The centerline, actual faces and applied field are unchanged at a given axial level.

The two types of refinement are different. The triangular current has constant divergence on each **triangle**, while the static control assumes one charge density per entire strip and rotational symmetry. Adding strips also replaces the diagonals. The new trial space generally cannot reproduce every old current exactly. The fixed-face comparison measures how sensitive the solution is to this triangulation change. It cannot isolate a corner charge effect on its own.

### The static ordering failed on both grids

In the [fixed-face results](evidence/strips.csv), compare consecutive meshes at the **same** axial level. Each change is the new value minus the preceding one. The predicted change comes from the smooth circle at the two static radii.

| Axial level | Strips per face | Change in R (Ω) | Change in X (Ω) | Predicted change in X (Ω) |
| ---: | --- | ---: | ---: | ---: |
| 1 | 1 → 2 | −0.43201 | +0.82075 | 0 |
| 1 | 2 → 3 | +0.16144 | −0.02198 | +0.27652 |
| 1 | 3 → 4 | +0.02461 | +0.05364 | +0.09819 |
| 2 | 1 → 2 | −0.38540 | +0.70578 | 0 |
| 2 | 2 → 3 | +0.19863 | −0.09638 | +0.27654 |

At level 1, [raising the observer order](evidence/strip_integration.csv) from 12 to 20, the triangle cubature degree from 5 to 6 and the distance cutoff from 2 to 2.5 changes the first two reactance steps to **+0.82077** and **−0.02206 Ω**. The change in the second step is 0.000084 Ω. This tests quadrature on a fixed discretization. The step varies substantially between axial levels. No precise limiting impedance follows from the nonmonotone sequence.

A practical consequence is to keep **two** separate refinement checks. Increase the number of sides to approach circular metal. Subdivide the existing faces to probe sensitivity of the numerical solution on fixed metal. Matching the electrostatic radius helps with the first comparison. It missed the sign and relative importance of the second set of changes.
