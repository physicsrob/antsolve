# A second calculation with triangular conductors

**The two discretizations agree more closely on the effect of allowing current around a wire than on the absolute impedance.** For the 10 mm right angle their estimates of the angular correction differ by 1.4%. On the doublet the difference is 2.1% on the same level-2 axial grid. The larger absolute differences are important. A polygon inscribed in a circle changes the metal as well as the current representation.

The [main calculation](methods.md) uses exact circular and curved geometry with analytic angular harmonics. Here a second integrator represents current crossing the edges of a triangular sheet. The straight, elbow and fan [geometries](facets.md) were built separately from the smooth model. The [doublet](faceted_line.py) shares the smooth model's ring centers and moving frame, so a mistake in the shared centerline could affect both. The two surface calculations share the time convention, drive definition and final far-field transform.

![Three views of the triangle meshes. A rounded elbow, a pair connected by a driven straight section at the base, and the fan branch joined along a sharp seam.](shapes.png)

*Local views at different magnifications, all with 12 sides. The [plot](shapes.py) uses level 2 for the compact bend and fan and level 1 for the line. The orange strip is the full impressed source on uninterrupted metal. The shading shows shape only.*

## Why compare changes?

On a straight cylinder with symmetric excitation, an angularly uniform solution is a strong control. The [triangulated dipole](evidence/rwg_straight.csv) at axial level 4 with 20 sides has $Z=84.96035+j49.26956$ Ω. This is about 0.103 Ω from the independent [circular solution](../galerkin/reference.md). The angular constraint below changes that polygon's solution by essentially zero on the tested straight meshes. The offset can exist without any physically excited nonuniform angular mode.

Keep the same assembled matrix on each polygon and repeat each edge flow around the cross-section. Use consistent signs for corresponding circumferential, longitudinal and diagonal edges. Let $P$ map coefficients of real Fourier functions at the sector angles into these signed edge flows. Solve $P^T A P u=P^T b$ and lift back to $P u$. Order 0 simply repeats each group, order 1 adds its sine and cosine, and `full` removes the constraint. The [projection](sectors.py) leaves the diagonal groups free to adjust. Imposing a particular linear profile on the diagonals as well altered even the straight-wire solution in a pilot comparison.

This gives a close analogue of the angular restriction on a round tube. The two spaces still differ. For example, repeating oriented fluxes can include uniform hoop flow. Subtract each model's own restricted result to study its response to the extra freedom. A related line of work is [Dommisse et al. on macro basis functions for wires](https://research.chalmers.se/en/publication/541355). Our restriction is an experiment with corresponding edge fluxes on regular strips, excluding branches.

## Compact right angle

At level 4 the bend has 112 axial bands. The [unrestricted calculations](evidence/rwg_bend.csv) and [sector restrictions](evidence/sectors.csv) use the same surface at each side count. The last column compares axial current through the two sectors adjacent to the inner extreme with that through the two adjacent to the outer extreme, at mid-bend.

| Sides | Edge unknowns | Full $Z$ (Ω) | Full minus repeated flux (Ω) | Inside / outside |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 2,680 | 47.22591 + j15.15042 | −0.00532 − j0.12232 | 1.670 |
| 12 | 4,020 | 47.27024 + j15.24258 | −0.00561 − j0.12782 | 1.715 |
| 16 | 5,360 | 47.28664 + j15.27836 | −0.00571 − j0.12975 | 1.731 |
| 20 | 6,700 | 47.29467 + j15.29703 | −0.00576 − j0.13063 | 1.738 |

The smooth model at level 4, order 4 gives −0.00585 − j0.13249 Ω and a pointwise ratio of 1.752. Sectors average over finite arcs. At 20 sides, the first harmonic leaves 0.302 mΩ of the polygonal correction unresolved. Two leave less than 1 µΩ. The absolute impedance difference to the smooth model is still 0.135 Ω at these settings. With 16 sides, increasing axial level from 4 to 5 adds 0.00572 + j0.03463 Ω while the sector ratio changes by less than 0.00003.

## The complete doublet

The [line calculation](evidence/rwg_line.csv) uses open rims, the full 14 m feeder reach, four polygonal turns and a 40 mm continuous driven span. It uses the same 196 axial bands as level 2 of the smooth calculation. A row's pattern change uses both transverse phasors, in relative $L^2$ norm compared with the same polygon under repeated edge flux. Parts per million refer to field amplitude.

| Sides | Unknowns | Full $Z$ (Ω) | Full minus repeated flux (Ω) | Pattern change (ppm) |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 4,696 | 358.41430 − j947.18700 | −0.01182 + j0.09053 | 71.57 |
| 12 | 7,044 | 358.09505 − j939.26424 | −0.01217 + j0.09571 | 76.63 |
| 16 | 9,392 | 357.97733 − j936.45291 | −0.01232 + j0.09761 | 78.47 |

The [smooth level-2 result](evidence/surface.csv) at order 2 is 357.79297 − j932.73736 Ω with correction −0.01247 + j0.09976 Ω. At 16 sides the absolute difference in reactance is **3.72 Ω**. The [radius experiment](radius.md) tests the consequence of inscribing the polygon. Keep that separate from the correction at fixed metal.

* On eight sides the change from axial level 2 to 3 in full reactance is +0.10443 Ω. The angular correction changes by just +0.00011 Ω in reactance. Raising the integration orders at level 2 moves $Z$ by 0.0071 Ω and the correction by less than 0.000005 Ω. Reversing all diagonals at level 1 changes the correction by about 0.00033 Ω. The nonplanar line need not have the same diagonal symmetry as a planar dipole.
* With equal arms, the common current across the two polygonal cuts at $z=8$ m is below $1.1\times10^{-15}$ A in the table. At 9 m / 11 m, level 2, 12 sides, the full edge solution gives −0.02312 + j0.41076 mA there. The [smooth order-2 answer](evidence/common.csv) gives −0.02307 + j0.41259 mA. The complex difference is **0.44%** of the latter amplitude. This is a single cut. The [spatial RMS ratio](sensitivity.md#what-a-symmetric-objective-cannot-see) is a separate measurement along the smooth line.
* Across these twelve meshes and integration settings, order 1 leaves less than 0.1 mΩ difference to the full edge result and order 2 less than 1 µΩ. The tests check signed currents using independently prescribed flows on both wires.

## Two three-way junctions

The [fan](facets.md#how-the-branches-meet) is a genuinely branching surface based on [fan_60.nec](../../benchmarks/models/fan_60.nec). Each equal-radius tube ends on two half-rims of its neighbors. We used a sharp welded union and drove the middle 10 mm of the 20 mm bridge. There is no unique way to infer a solder joint from a deck of centerlines. Here the two surface seams and the three-way point in a wire calculation have different locations.

| Axial level | Sides | Edge unknowns | $Z$ (Ω) | Right horizontal current (mA) | Right elevated current (mA) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 16 | 4,000 | 80.95968 + j43.20922 | 8.9262 − j5.9343 | 0.6754 + j0.7060 |
| 3 | 16 | 6,016 | 81.01418 + j43.34027 | 8.9109 − j5.9378 | 0.6742 + j0.7063 |
| 4 | 12 | 6,024 | 81.00070 + j43.39366 | 8.9071 − j5.9402 | 0.6736 + j0.7042 |
| 4 | 16 | 8,032 | 81.03606 + j43.39298 | 8.9047 − j5.9392 | 0.6738 + j0.7064 |

[The table](evidence/rwg_fan.csv) reports outgoing current into each branch across its whole trimmed rim. At the last setting the bridge carries −9.5785 + j5.2328 mA. Summing over the three groups cancels every shared edge by construction. This continuity check can catch sign and grouping mistakes. It gives no accuracy guarantee for the split. The [graded reduced wire control](fan_wire.md) at level 4 gives 81.596 + j44.844 Ω and the wire result moves 0.887 Ω under another spacing choice. Both models still have material discretization uncertainty. The data cannot attribute the difference to any single junction effect.

## How the triangle operator is checked

[The implementation](rwg.py) uses a [Rao–Wilton–Glisson basis](https://doi.org/10.1109/TAP.1982.1142818) normalized to **total current** across a shared edge. On each adjacent triangle with area $S$ and vertex $\mathbf v_i$ opposite the edge the basis is $\pm(\mathbf x-\mathbf v_i)/(2S)$, with surface divergence $\pm 1/S$. Signs oppose across the shared edge. There is no basis function carrying current off the open rim. The [geometry tests](test_facets.py) check incidence, orientation, intended openings, drive area, welded seams and physical coordinates.

[The triangle integrator](rwg.cpp) accumulates normalized moments of the Green function and its first vector and mixed moments in centroid coordinates. For close pairs it integrates $1/R-k^2 R/2+k^4 R^3/24$ and its source first moment analytically by planar divergence, using edge integrals and the solid angle. See [Wilton et al. on polygonal source potentials](https://doi.org/10.1109/TAP.1984.1143304). The observer rule clusters Gauss points at the triangle edges with $u^2(3-2u)$ in a collapsed square. It chooses the shortest side as base. For strongly unequal panels, the larger source receives the analytic integral. Otherwise average both orders of close-pair testing. For the smooth remainder and separated triangles use symmetric degree-5 or degree-6 [triangle cubature](https://doi.org/10.1002/nme.1620210612) with 7 or 12 points.

[The integration tests](test_rwg.py) check polynomial moments and compare self, shared-edge and disjoint integrals with independent transformations, including differences that cancel the large scalar term. For arbitrary complex edge coefficients on the fan, they also check the impressed work, integrated surface divergence against plane waves and the radiated power against the real part of the operator. The final field projection and sphere grid are shared with the tube calculation. The current quadrature, Green function integration, basis and assembly are separate.

Reversing every diagonal on the planar fixtures is a mirror test. Alternating diagonals changes the basis on the same flat quadrilaterals. For example, at level 3 and 12 sides, alternating the fan diagonals changes reactance from 43.33778 to 43.30923 Ω. Raising the integration orders there changes it by less than 0.00001 Ω on the plain grid. This separates basis sensitivity from that integration refinement. [Run the groups](methods.md#reproduce-the-study) `triangles` and `ladder` to reproduce the two sweeps.
