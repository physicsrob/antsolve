# Predictions from the original wire mesh

## Prospective plan

**Question.** Does the largest local departure from the perfect electric conductor (PEC) boundary condition identify a subdivision that improves independently measured quantities? This is a prospective comparison on familiar examples. The doublet in particular was studied before this plan. These results cannot qualify a solver or establish a general refinement rule.

The plan uses only the five original models and eligible groups in [fixtures.py](fixtures.py) at `47e9894`. Use exactly one unmodified Antsolve solve per model. No trial subdivisions, impedance changes or far fields enter the predictions. Publish all predictions before evaluating any of the proposed subdivisions in this study. The evaluation will separately check power, impedance and pattern behavior.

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

## Frozen predictions

[Predictions](evidence/predictions.csv) were frozen at `e4ca015` after registration in `085bfb5`. Each row identifies a case and a one-based group in fixture order. Within each case `rank` is the primary ordering and `flux_rank` is secondary. Neither ranking has been adjusted. The integral columns are `axial_V2`, `circumferential_V2`, their sum `tangent_V2`, `abs_flux_W` and `signed_flux_W`. A prefix of `low_` or `offset_` denotes the two registered sampling controls.

| Antenna | Groups | First by tangential E | First by absolute flux |
| --- | ---: | --- | --- |
| Straight dipole | 10 | 1, tips | 10, next to drive |
| Bent dipole | 19 | 19, tip on second arm | 9, next to drive on first arm |
| Parallel wires | 10 | 1, all four tips | 1, all four tips |
| Doublet and feeder | 24 | 10, arm tips | 1, arms at the feeder junction |
| Yagi | 30 | 11, driven-element tips | 20, next to drive |

The two laws nominate different regions in four of the five antennas. The field residual favors open tips throughout. On the parallel wires, 78.1% of the leading integrated squared field residual lies around the circumference. The signed flux of that same group is only 0.25% of its absolute flux. Directional cancellation matters even within a single eligible choice.

### Measurement checks

Both controls preserve all five first choices in each ordering. Across all 93 groups the lower order changes no primary ranks and 13 secondary ranks. The offset changes neither ordering. The most sensitive primary integral changes by 6.65% at lower order on doublet group 9. The primary winners all change by less than 0.03%. The flux magnitudes are more sensitive. At lower order the absolute flux for the straight dipole tips grows by a factor of 42.76 and the leading parallel group grows by a factor of 6.12. Use the registered ranks as predictions with these limitations. A stable first choice does not establish accurate flux integration.

After freezing the predictions, we doubled the original rule to 16 axial nodes per half and 32 azimuths. This supplementary check kept every rank in both orderings. Among all groups the largest changes relative to order 8 were 0.115% or less in the integrated squared field and 1.67% or less in the absolute flux. Among the winners the changes were below 0.006% and 0.27%, respectively. This checks sampling of the original solution. Only a separate experiment can establish whether subdividing these groups helps.

### Reproduction

From the checkout with NumPy and PyTorch installed, keep generated files outside the research archive.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p .build
python -m compatibility.validation.mesh.predict > .build/predictions.csv
python -m unittest tests.test_mesh_prediction
python - <<'PY' > .build/predictions-16.csv
from compatibility.validation.mesh import predict
predict.RULES = (("", 16, 0.0),)
predict.main()
PY
```

The five solves cover 187 eligible wire segments. The two registered rankings use the same 47,872 field locations. Including both controls gives 107,712 locations and no additional solves. Two runs of the registered calculation on this CPU took 62 and 64 seconds including interpreter startup on one thread with Python 3.12.3, NumPy 2.5.5 and PyTorch 2.13.0+cpu. Both produced SHA-256 `5243ce3b8ef18f959c8c88d24d9705cdfe4b31b148d54e59a2f775339fef472b`. Last digits can depend on the numerical environment. The [tests](../../../tests/test_mesh_prediction.py) check the cylinder weights, exterior coordinates, flux sign and cancellation, exact tie policy and ordering of the archive. The added order-16 check uses a separate original-mesh solve per antenna.
