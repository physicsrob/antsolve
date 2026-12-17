# Predictions from the original wire mesh

## Prospective plan

**Question.** Does the largest local departure from the perfect electric conductor (PEC) boundary condition identify a subdivision that improves independently measured quantities? This is a prospective comparison on familiar examples. The doublet in particular was studied before this plan. These results cannot qualify a solver or establish a general refinement rule.

The plan uses only the five original models and eligible groups in [fixtures.py](fixtures.py) at `47e9894`. Use exactly one unmodified NEC-Neo solve per model. No trial subdivisions, impedance changes or far fields enter the predictions. Publish all predictions before evaluating any of the proposed subdivisions in this study. The evaluation will separately check power, impedance and pattern behavior.

### Two physical tests

On an undriven PEC surface in air the total tangent electric field vanishes. This also forces the normal component of the time-averaged Poynting vector to vanish. See [King, Fikioris and Mack, *Cylindrical Antennas and Arrays*, equations 1.13 and 1.14](https://assets.cambridge.org/97805214/31071/excerpt/9780521431071_excerpt.pdf#page=5). Each prediction uses the exterior fields returned by the existing thin-wire model at a nominal cylindrical surface. Let **t** be the unit wire direction, **n** the outward radial unit vector and **c** = **t** × **n**.

1. **Primary.** For each group integrate |**E** · **t**|² and |**E** · **c**|² over the sampled lateral area of every member. Record these two components separately and rank by their sum, ∫|**n** × **E**|² dA in V². This is the integrated squared magnitude of the vector boundary residual.
2. **Secondary.** Set p = ½ Re[(**E** × **H**\*) · **n**] in W/m² for peak phasors. Rank separately by ∫|p| dA in W. Also report ∫p dA to show cancellation. These are surface tests on the sides of the conductor. A power budget for a region would require a closed surface. Both tests involve the same electric field and can share a model error.

The exact PEC target is zero for both tests. The prediction that a larger violation will benefit more from an axial split is a hypothesis. A wire model with only axial current may exhibit a persistent circumferential residual. No combination of these rankings or pass threshold is used.

### Sampling, ordering and checks

* Each member is an original segment of length L and radius a. Exclude the driven segment and all other spans omitted by the fixture groups. Cover the side from 2a to L − 2a along each eligible segment. This keeps samples clear of tips, intersections and transitions into the driven region, at the cost of leaving parts of the wire untested. Stop on any L ≤ 4a.
* On **each** half, use eight Gauss–Legendre nodes u on (0, 1). Measure distance d = 2a exp[u log(L / 4a)] from that half's end. Use the Jacobian d log(L / 4a). Sample 16 equally spaced azimuths with zero at the normalized transverse projection of the first least-aligned Cartesian axis in x, y, z order. Complete the frame by a right-handed rotation around **t**. Use area element a dd dφ. No end caps or interpolation from reported field tables.
* Number groups from 1 in fixture order. For each case rank largest first using each integral rounded to 12 significant digits, breaking ties by smaller group number. No change in ordering is allowed from later controls. Rank 1 nominates the single split. Multi-group trials take successive ranks in order. Each choice in a given case costs the same number of added segments. No comparison of magnitudes between different antennas is intended.
* Repeat at four nodes per half and eight azimuths, then repeat the original rule at radius a + 10 nm using the same nominal area weights. The offset tests sensitivity to approaching the surface from outside. The boundary condition applies at the surface. Record changes in rank, including the winner, and in the raw integrals. Report any ranking disagreements. Verify the numerical area against 2πa(L − 4a), frame orthogonality, eligible membership and complete rankings. Stop on nonfinite data.
