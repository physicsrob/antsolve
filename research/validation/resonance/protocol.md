# Resonance from dimensions on the York square

Fix this procedure before running a frequency search. The measurements
and the [earlier results at those frequencies](../square/README.md)
are known. This is a retrospective test of the forward prediction.
The search takes only the twelve nominal heights, metal diameter and
screen dimensions from the apparatus. No measured frequency, impedance
or fitted length enters a frequency search, including mesh selection.

1. Keep the [two connected wire grids](../square/wire-plan.md) for
   NEC2DX and OpenNEC 2.5.1 and the [two surface meshes](../square/method.md)
   for Antsolve. Use the same drive width on all three. Hold the mesh
   fixed through the entire search. Size each mesh by the same design
   rule, a rod height of 0.225 wavelengths (90% of a quarter wave).
   Always score the finer result. Use the coarse one to check sensitivity.
2. Seek a series resonance in the quarter-wave band. Use the convention
   exp(+jωt), with the input reactance crossing from negative to positive.
   Set u = height in mm × frequency in MHz / 299800. Sweep u = 0.20
   to 0.26 in steps of 0.01 on the coarse grid. On the finer mesh
   start at 0.20, 0.23 and 0.26. Require one rising crossing on each
   sampled grid. Flag multiple or missing crossings. This identifies
   the quarter-wave branch at the sampled resolution, without proving
   that a narrower pair of crossings cannot exist.
3. Refine inside the bracket by inverse quadratic interpolation with
   a secant or bisection fallback. Re-solve at the proposed answer.
   Require |X| ≤ 0.005 Ω in Mann’s doubled impedance, positive input
   resistance and an opposite sign within 0.02% in frequency. An
   interpolated zero without a direct check is insufficient. Record
   the actual solves. Flag any failures and retain all twelve heights
   in the accounting.
4. Compute the fractional error of the predicted frequency relative
   to the measured one, positive for a prediction too high. Report
   its mean absolute value over the twelve. Also give the largest
   absolute error, numerical mesh sensitivity and absolute power
   discrepancy at the predicted frequencies. Keep a 1% power check
   and flag any mesh change over 0.25% in frequency. Neither an
   energy check nor a mesh comparison measures physical accuracy.
   Do not replace or adjust the prediction after these checks.

As a separate inverse test take the measured frequency as the design
target. Start with the published length and hold the sheet, feed width,
diameter and number of mesh intervals fixed. Change only the rod length.
Re-solve at the proposed cut, retaining at least the 74, 295 and
803 mm cases. Report the signed difference from the published nominal
cut in mm, positive when the model calls for a longer rod. The rods had
a quoted 1 mm cut tolerance. A length inferred by simple frequency
scaling would also scale the finite screen and the feed.

## Inverse calculation details

Use **all twelve rods**. At the target in Table 2.3 take the original
[coarse and fine solutions](../square/README.md) as the starting
points, including their meshes. These cuts answer what each model
would recommend changing at the known target. The forward search above
uses only its independently sized meshes.

For each starting point test a rod 8% longer if the reactance is
negative, 8% shorter if positive. Require a bracket. Preserve both
end regions of the tube, stretching only its middle. Keep the wire
feed segment intact and stretch the body above it. Use the same root
and verification rules, this time in mm. Flag changes larger than
1 mm between meshes. Always score the fine mesh, with 1 mm taken as a
scale for comparison and no claim of exact as-built lengths. Keep the
frequency and length scores separate. A model with a flatter local
reactance curve in frequency than in length need not have the same
relative errors in the two tests.
