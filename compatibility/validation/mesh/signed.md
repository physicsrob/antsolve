# Can signed work predict the effect of a local split?

## Plan fixed before the frequency change

This is an **exploratory follow-up**. The [first trial](protocol.md) and the original-frequency [accounting identity](theory.md) motivated this question. The same five geometries, including the source placements, are familiar. Move every frequency up by 10% once, before examining any response at the new frequencies. Keep all 93 eligible groups and bisect one group at a time. There are no new model files. These observations measure transfer within a geometry. They cannot establish a general rule.

For each new original solve let D = Pfar − Pin in W. Define Vg as the sum on the original group of the signed inter-test power term from the accounting identity. On a segment with midpoint c, this term is

    −½ Re ∫ I*(s) [E_T(s) − E_T(c)] ds

Here E_T is the continuous axial test field of the ordinary softened wire operator. This term is a contribution to the model's power discrepancy. Its spatial allocation differs from the outward Poynting flux through a physical box.

**Prediction.** Suppose a split were to attenuate Vg slightly without changing anything else. The derivative of |D − t Vg| at t = 0 would be −sign(D) Vg. Thus predict improvement for sign(D) Vg > 0 and deterioration for sign(D) Vg < 0. Predict no change for zero. Rank by descending sign(D) Vg with ties broken by group number. Use order 32 for Vg and compare to order 16. Compute D with the same unrounded order-24 far integral and peak-phasor terminal power as the first trial. Record the signed contributions and freeze the entire ordering before solving any new split.

**Falsification.** Neither attenuation nor locality follows from a conservation law. For each proposed split re-solve the full coupled system. Compare |100 D / Pin| in percentage points to the original and rank against the other choices at equal cost. Use six decimal places in percentage points to report ties, as before. Compare predicted and observed direction across all groups. Report order sensitivity and how many would improve by chance under a uniform choice. Also check the assumptions directly in watts. Count how often the absolute contribution of the same physical spans decreases, and how often the remaining change in D, excluding those spans, exceeds the change on the split spans themselves. Repeat the accounting at orders 16 and 32 to check small differences. Do not choose a new frequency, sign or predictor after seeing outcomes. No changes to the solver, any compatibility mesh or the original experiment.

