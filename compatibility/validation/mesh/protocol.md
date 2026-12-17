# Prospective comparison of local refinement choices

## Scope

The question is whether the largest **physical violation on an original mesh** identifies a place where axial subdivision reduces a *different* violation. The five [fixtures](fixtures.py) are established free-space examples at their original frequencies. The four deck names select the corresponding [free-field inputs](../../../benchmarks/models/). The fifth is the centered [doublet](../ladder.py) with 10 cm spacing and 1 m segments outside its 1 V source. All five use a single real 1 V peak source and the ordinary thin-wire kernel. They are familiar examples. The doublet already informed the question. No result here measures independent NEC-2 qualification.

The primary ordering follows the [prediction protocol](prediction.md) at Git commit `085bfb5`. The second ordering is a separate hypothesis. Commit the coarse predictions before running any refined solves in this study. The prediction process cannot see the outcomes. Use both orderings as recorded even if angular sampling or slight changes in probe position move a winner.

## Interventions

Keep the conductor centerlines, radii, shared endpoints, source segment endpoints and physical voltage fixed. Remap the segment number on its original tag. For each group in fixture order halve its member segments once. Make every possible choice of one group and every distinct pair of groups. Within each antenna the same budget gives the same final segment count. The two budgets test the first and the first two predictions respectively. This is a test of the initial decision. There is no re-ranking using trial results.

| Antenna | One group | Choices | Pairs |
| --- | --- | ---: | ---: |
| Straight dipole | Reflected pair | 10 | 45 |
| Bent dipole | One span, excluding the driven span | 19 | 171 |
| Parallel wires | Reflected pair on both aligned wires | 10 | 45 |
| Doublet | Matching arms or matching line positions | 24 | 276 |
| Yagi | Reflected pair on a single element | 30 | 435 |

## Readouts in priority order

1. **Out-of-sample law.** Compare the magnitude of the full-sphere power error in percentage points, 100 |Pfar / Pin − 1|, with that on the original mesh. Compute Pin from the source current. Integrate both complex polarizations with Gauss–Legendre in cos θ and periodic trapezoids in φ. Retain the sign of the error. Use orders 12 and 24 with twice as many azimuths. A lower error is improvement on this law. Report the signed change and rank against every equal-cost alternative in that antenna. Report ties at displayed precision and sensitivity to angular integration. No aggregate score or calibrated threshold.
2. **Local test for cancellation.** For each original mesh and single-group trial integrate real outward Poynting flux through a fixed box enclosing the drive. For half and Yagi use a cube of side 0.06 m centered on the source, for bend a 0.08 m cube centered at the elbow, for parallel wires a 0.06 m cube centered midway between the two wire centers. For the doublet repeat the 1 m source and junction cubes from the [previous experiment](../log.md#local-power-balance-at-the-feeder-bends). Exclude the metal cross sections from the crossing faces. Repeat at two surface integration orders, retain the signed source balance (outflow minus accepted input), its complement (far power minus outflow) and the passive junction outflow where applicable. Report residuals and integration sensitivity separately. Any apparent global improvement can coexist with greater local errors.
3. **Engineering sensitivity.** Compare complex impedance and both complex far-field components against a separate sequence using 2, 3 and 4 subdivisions on all non-source spans, including the two unmatched Yagi centers. Hold the driven segment and the matched segment on the parallel wire fixed. Use absolute complex impedance distance in Ω and relative integrated RMS field distance at the same 1 V, common phase and origin. Report distances to factor 4, sensitivity to switching the comparison to factor 3 and the movement of the comparison meshes themselves. These comparison solves share NEC-2 assumptions and have no status as physical truth.

The primary evidence is the comparison within each original antenna. Report the original, proposed, median and best available power errors, the number of strictly better equal-cost choices, and the behavior of the other readouts even if they disagree. Do not interpret each subdivision as an independent antenna. A match to a historical solver establishes replay only. Keep the original files intact and the study outside the compatibility score.

