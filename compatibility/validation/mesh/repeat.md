# Does the signed-work rule survive a second split?

## Plan fixed before any new solves

Keep the [signed trial](signed.md)'s five antennas at 1.1 times their original frequencies. The antennas and earlier original-frequency pair data are familiar. The changed-frequency split outcomes were unknown at dispatch. This tests one more step on the same examples, with no claim of independent validation.

For each antenna bisect [the frozen](evidence/signed-predictions.csv) rank32 = 1 group even if it hurts. Re-solve and apply the same rule to the remaining original groups. Sum signed inter-test work over their unchanged spans, skipping both children of each bisected span. Check segment mapping against physical endpoints. Rank by descending sign(Pfar − Pin) times group work, breaking ties by lower group number. Use order 32 and check order 16. Commit all 88 predictions before any two-group solve. No stopping rule, alternate frequencies or further subdivisions.

Re-solve every eligible second choice with the same fixed 1 V source span, symmetries and alignments. Measure signed error 100 (Pfar / Pin − 1) in percentage points with each solve's accepted power and order-24 far integral, checking order 12. Rank absolute error within each antenna conditional on that fixed first split, counting strictly smaller errors at six decimal places. Compare the refreshed winner to stopping after the first split, taking the original rank32 = 2, and the best remaining choice. Report how often the predicted direction matches the change in absolute error and how many choices improve.

## Results

**The refreshed choice made four of five balances worse.** Only the doublet improved. On that antenna 20 of the 23 possible second splits improved the balance. Every antenna had an improving choice. In the only two cases where refreshing changed the choice, it picked the worst remaining group.

Each arrow shows the group bisected and the resulting signed error in percentage points. Change measures the increase in absolute error from stopping after the first split, calculated before rounding. Rank compares the refreshed choice with all second choices on that antenna. The last two columns count choices beating that stop and choices whose direction was predicted correctly.

| Antenna | Original | Stop after first | Refreshed second | Change | Rank | Original runner-up | Best second | Improved | Correct |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Straight dipole | −0.080691 | 9 → −0.006582 | 1 → +0.013548 | +0.006965 | 7/9 | same | 2 → −0.000717 | 1 | 5 |
| Bent dipole | −3.705563 | 8 → −3.675327 | 11 → −3.683563 | +0.008236 | 15/18 | same | 19 → −3.661884 | 6 | 9 |
| Parallel wires | −0.079889 | 9 → +0.112905 | 10 → −7.090965 | +6.978060 | 9/9 | 1 → +0.142380 | 8 → +0.092504 | 5 | 4 |
| Doublet | +22.828814 | 1 → +11.583063 | 11 → +10.556001 | −1.027063 | 2/23 | same | 24 → +10.534148 | 20 | 18 |
| Yagi | −0.077733 | 19 → +0.000846 | 20 → −6.029664 | +6.028817 | 29/29 | 11 → +0.017255 | 30 → +0.000769 | 6 | 18 |

On the parallel wires and Yagi the first split flipped the sign of the global discrepancy. The original runners-up fell to last in the refreshed predictions and ranked 8/9 and 27/29 in the solves. The new winners straddled the fixed feed. Their signed work was about 101 and 12,531 times the remaining discrepancy in watts, respectively. A favorable derivative for infinitesimal attenuation gives no bound on the effect of a full bisection. Both crossed zero by a wide margin.

Across the [88 predictions](evidence/repeat-predictions.csv) and [conditional solves](evidence/repeat-outcomes.csv), 54 directions agreed, 38 splits improved, and one tied the first split alone (doublet group 18). Doublet groups 17 and 20 tied for rank 19. Work orders 16 and 32 agreed on every rank and direction. Far orders 12 and 24 differed by at most 1.34 × 10⁻¹³ percentage points, leaving ranks and directions unchanged.

The plan was frozen at `dd9a56b` and predictions at `da239ea`. Run `python -m compatibility.validation.mesh.repeat predict` and `python -m compatibility.validation.mesh.repeat evaluate` from the repository root. Each prints CSV. Evaluation reads the committed predictions.
