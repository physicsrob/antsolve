# Follow-up plan for step size and local motion

The [first study](protocol.md) at `201e498` found a mesh on every layout that passed the extra checks at 5%, yet the separate rule found only two. It takes progressively smaller relative steps. This follow-up asks if keeping the challenge at a factor of two makes a stopping decision more useful. It is exploratory. We already know how the antennas behave.

Keep the original eight layouts, frequencies and look directions. Use a new common starting mesh per family. On the starting geometry, limit each ordinary leg to 30 mm segments on the dipole and Yagi and 0.85 m on the doublet. Start with one uniform drive span. Reuse the resulting counts on the selected geometry. These limits keep an eightfold challenge under 512 segments on these controls. Some short segments stress the thin-wire calculation.

## Choose before inspecting new tests

Compare two rules for the joint request at 1% and 5% on every layout. Both check ordinary wires only, drive only and both together, as in the [first study](protocol.md). Preserve the same sample metric, first passing candidate, warning and fallback rules.

| Rule | Candidates k | Next count multiplier | Maximum batched solves |
| --- | --- | --- | --- |
| Increment | 1, 2, 3, 4 | k+1 | 13 |
| Double | 1, 2, 4 | 2k | 10 |

Cache shared solves. Archive both sets of decisions and commit them before the following tests. Compare false reassurance, unresolved cases, number of solves and maximum trial size. Fewer calls can still mean a more expensive search. The initial seed, frequency list, angles, geometry and expansion of the driven span are identical for the two rules.

## Test new placements

Use the independent reconstruction for k = 1, 2, 3, 4, including candidates neither rule chose. Verify uniform reconstruction within 1e−7 on the same measurements as before. All five configurations keep the endpoints, voltage, radius, environment, and aligned parallel cuts. An attached route means an ordinary named wire with a terminal at one end.

| Configuration | Change from candidate |
| --- | --- |
| Uniform | None |
| Near | Halve the length of the first passive segment next to **each drive terminal** by moving one boundary. Its neighbour absorbs the difference. |
| Far | Make the same change at the opposite end of each attached route. On the doublet these are the two feeder ends at the arms. On the other antennas they are the two driven-element tips. |
| Recut | Replace every ordinary count n with floor(1.5n)+1. Use equal lengths within each leg. |
| Recut with drive | Use those same ordinary cuts and divide the drive into ceil(1.5k) uniform parts. |

Require the joint target on each change from uniform and on the difference between the two recuts, which isolates the change in drive division. Report near and far separately. One motion cannot identify a unique cause of error. Keep the original search and extra checks distinct. Evaluate power separately in free space at both quadrature orders on each uniform return, as in the first study.

A rule that passes on the search meshes and fails these new checks is insufficient as a general stopping criterion. No rule will become a production default on the basis of these eight cases. Keep geometry optimization and updates to field calculations out of this comparison.
