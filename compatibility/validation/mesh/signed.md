# Can signed work predict the effect of a local split?

## Plan fixed before the frequency change

This is an **exploratory follow-up**. The [first trial](protocol.md) and the original-frequency [accounting identity](theory.md) motivated this question. The same five geometries, including the source placements, are familiar. Move every frequency up by 10% once, before examining any response at the new frequencies. Keep all 93 eligible groups and bisect one group at a time. There are no new model files. These observations measure transfer within a geometry. They cannot establish a general rule.

For each new original solve let D = Pfar − Pin in W. Define Vg as the sum on the original group of the signed inter-test power term from the accounting identity. On a segment with midpoint c, this term is

    −½ Re ∫ I*(s) [E_T(s) − E_T(c)] ds

Here E_T is the continuous axial test field of the ordinary softened wire operator. This term is a contribution to the model's power discrepancy. Its spatial allocation differs from the outward Poynting flux through a physical box.

**Prediction.** Suppose a split were to attenuate Vg slightly without changing anything else. The derivative of |D − t Vg| at t = 0 would be −sign(D) Vg. Thus predict improvement for sign(D) Vg > 0 and deterioration for sign(D) Vg < 0. Predict no change for zero. Rank by descending sign(D) Vg with ties broken by group number. Use order 32 for Vg and compare to order 16. Compute D with the same unrounded order-24 far integral and peak-phasor terminal power as the first trial. Record the signed contributions and freeze the entire ordering before solving any new split.

**Falsification.** Neither attenuation nor locality follows from a conservation law. For each proposed split re-solve the full coupled system. Compare |100 D / Pin| in percentage points to the original and rank against the other choices at equal cost. Use six decimal places in percentage points to report ties, as before. Compare predicted and observed direction across all groups. Report order sensitivity and how many would improve by chance under a uniform choice. Also check the assumptions directly in watts. Count how often the absolute contribution of the same physical spans decreases, and how often the remaining change in D, excluding those spans, exceeds the change on the split spans themselves. Repeat the accounting at orders 16 and 32 to check small differences. Do not choose a new frequency, sign or predictor after seeing outcomes. No changes to the solver, any compatibility mesh or the original experiment.


## What happened

The plan is in commit `cf14801`. The [predictions](evidence/signed-predictions.csv) were fixed in `9a12912`, before the [shifted-frequency trials](evidence/signed-outcomes.csv) in `8e58a67`. The doublet ran at 7.81 MHz. The others ran at 329.7717038 MHz. Directions and equal-cost ranks use six decimal places in percentage points, where lower absolute error ranks first. The table shows the sign of the error, rounded for readability.

| Fixture | Group | Original error | After split | Rank | Improving choices | Directions correct |
|---|---:|---:|---:|---:|---:|---:|
| Straight dipole | 9 | −0.080691 | −0.006582 | 1/10 | 3/10 | 6/10 |
| Bend | 8 | −3.705563 | −3.675327 | 1/19 | 7/19 | 9/19 |
| Parallel wires | 9 | −0.079889 | +0.112905 | 9/10 | 3/10 | 4/10 |
| Doublet | 1 | +22.828814 | +11.583063 | 1/24 | 21/24 | 20/24 |
| Yagi | 19 | −0.077733 | +0.000846 | 1/30 | 18/30 | 22/30 |

**Four best first choices, with an important control.** The same five groups had the lowest global power error at the *original* frequencies. Reusing those group numbers would do equally well here. No antenna is new, and a good relative rank on the bend moves its absolute error by only 0.0302 points.

The sign predicted improvement 80 times. Of those, 50 improved, 28 worsened and 2 tied at the stated precision. Of 13 predicted deteriorations, 11 worsened and 2 improved. This gives 61 matching directions in 93 choices sharing just five initial solutions. Counts within each antenna carry more information than a pooled percentage. The [second step](repeat.md) tests what happens on the changed meshes.

### What moved in watts?

The first two columns count trials of the assumptions. The last two give signed changes **only for the nominated split**, in µW. “Rest” is the entire change in D minus the change in Vg. It includes all other spans, source work, center discrepancies and small differences between numerical projections.

| Fixture | Smaller absolute Vg | Change elsewhere larger than on group | Change on group, µW | Change elsewhere, µW |
|---|---:|---:|---:|---:|
| Straight dipole | 4/10 | 0/10 | +1.137 | +0.122 |
| Bend | 9/19 | 6/19 | +0.518 | +0.032 |
| Parallel wires | 5/10 | 0/10 | +0.916 | +0.115 |
| Doublet | 19/24 | 4/24 | −27.714 | −0.315 |
| Yagi | 18/30 | 1/30 | +0.594 | +0.065 |

On the parallel wires the assumed local improvement actually occurred. The original deficit was 0.427 µW. The total correction was +1.031 µW, leaving **0.605 µW excess**. Correctly predicting the direction of a small change cannot prevent a finite split from overshooting. On the doublet the original excess was 66.045 µW and the change on the chosen group explains nearly all the 28.029 µW reduction.

Doubling the line-work order left all original ranks and signs unchanged and gave the same two counts in every row. The largest change in a group contribution across originals and splits was below 4.1 × 10⁻¹⁴ W. The two angular rules agreed on the power errors to within 2 × 10⁻¹³ percentage points. Those checks concern integration only.

### Why the identity gives no automatic split rule

The derivative above assumes nonzero D and fixed, positive input power. At zero D the right derivative of $|D-tV_g|$ is $|V_g|$, so a prediction of zero there would only be a tie convention. Every original D here was nonzero. If the input power also changes, the derivative of the percentage error contains another term $-100|D|P_\mathrm{in}'/P_\mathrm{in}^2$. On the bend, three choices change direction when comparing absolute watts against percentage error.

As a [negative control](../../../tests/test_mesh_signed.py), split the two passive segments next to the original dipole drive and **keep the continuous current exactly the same**. Translate the sine and cosine coefficients to the new centers. The same current has the same far field and port work. The variation on these spans changes by −244.650 µW. The discrepancy at the centers changes by +244.650 µW. Their sum is invariant because the two terms on a passive span add to the same integral of field against current. A new solve changes that current, and there is no law specifying how the two contributions must move.

The [calculation](signed.py) therefore reports evidence about the present solution. A proposed improvement still needs a trial solve and separate engineering checks.
