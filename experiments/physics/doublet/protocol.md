# Passive ring probe protocol

Fixed before any new ring residuals or 12 m / 8 m solutions were evaluated.
The [prior study](reduction.md) already revealed the 9 m / 11 m current peaks.

1. Use the same 7.1 MHz doublet, 1 V drive and order-three matrix. Probe
   every node of the straight paired span, including both tangents.
   Pair equal-height nodes in the common and differential facing frames.
   At each node test every nonconstant axial cosine and sine through
   order three with a linear hat and the hoop current that gives zero
   surface divergence. Apply the unprojected operator to the reduced
   solution and form the residual. Use no reference current, interface
   flags or distance to either turn in the score.
2. The primary score is the area RMS of the projection of the tangential
   field onto these tests on the two adjacent panels of each wire, using
   the physical test Gram matrix. Record the Euclidean norm of the raw
   voltage moments as a control. Rank all rings separately for each mode.
   Judge location by an exact match to the ring of maximum angular RMS
   current difference from unrestricted order three. Judge improvement
   by whether successive decreases in that peak error are accompanied by
   decreases in the maximum field score. Report failures and ties.
3. Check CD margins 0 through 5 and local margins 0, 2, 3 and 5 from
   [the existing definitions](reduced.py) on the 98 and 196 panel meshes.
   Reuse the archived 9 m / 11 m peak labels. On the 98-panel mesh also
   apply a fourth-order operator and tests to the *unchanged* order-three
   currents to check for unresolved content outside the comparison.
4. Reserve 12 m / 8 m arms on 196 panels with the same ten restrictions.
   Compute all scores before solving the unrestricted system. Keep the
   same ranking, normalization and comparison rules. Do not tune a margin.
