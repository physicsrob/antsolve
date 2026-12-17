# Does the signed-work rule survive a second split?

## Plan fixed before any new solves

Keep the [signed trial](signed.md)'s five antennas at 1.1 times their original frequencies. The antennas and earlier original-frequency pair data are familiar. The changed-frequency split outcomes were unknown at dispatch. This tests one more step on the same examples, with no claim of independent validation.

For each antenna bisect [the frozen](evidence/signed-predictions.csv) rank32 = 1 group even if it hurts. Re-solve and apply the same rule to the remaining original groups. Sum signed inter-test work over their unchanged spans, skipping both children of each bisected span. Check segment mapping against physical endpoints. Rank by descending sign(Pfar − Pin) times group work, breaking ties by lower group number. Use order 32 and check order 16. Commit all 88 predictions before any two-group solve. No stopping rule, alternate frequencies or further subdivisions.

Re-solve every eligible second choice with the same fixed 1 V source span, symmetries and alignments. Measure signed error 100 (Pfar / Pin − 1) in percentage points with each solve's accepted power and order-24 far integral, checking order 12. Rank absolute error within each antenna conditional on that fixed first split, counting strictly smaller errors at six decimal places. Compare the refreshed winner to stopping after the first split, taking the original rank32 = 2, and the best remaining choice. Report how often the predicted direction matches the change in absolute error and how many choices improve.
