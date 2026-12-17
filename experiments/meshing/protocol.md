# Can we choose cuts for a fixed antenna?

This is a development experiment on the wire API at `00c8cf9`. Register this plan before running the search. Commit the measurements and decisions before evaluating the additional challenges. The [earlier geometry searches](../design/results.md) and [energy checks](../design/balance.md) informed this plan. The models are familiar. The question concerns sensitivity to changes in discretization. No field equations, geometry, source extent or material properties may change in a comparison.

## Fixed examples

Use the [existing cases](../design/problems.py) at their starts and the single selected geometry on each [archived trajectory](../design/evidence/training.csv). Reuse the routed doublet in free space as a separate control at both geometries. This gives eight layouts including environments. The free copy uses the same dimensions as the soil example. Preserve the exact endpoints, joints, polarity, radius and total peak voltage. Use the original per-leg segment counts and one part across the active span as the seed.

| Family | Frequencies in MHz | Azimuth, elevation in degrees | Seed segments |
| --- | --- | --- | --- |
| Dipole | 299.792458 | 0, 0 | 21 |
| Yagi | 299.792458 | 0, 0 | 63 |
| Routed doublet, GN 0 with εr = 13 and σ = 0.005 S/m | 7.1, 14.2, 28.4 | 60, 15 | 49 |
| Same doublet in free space | 7.1, 14.2, 28.4 | 60, 15 | 49 |

## What counts as a change?

The **primary request** is 1% for both complex feed impedance and linear total gain at the specified direction, at every listed frequency. Also report impedance alone at 1%, and both requests at 5%. The requests share data. Count results per request across the eight layouts. Keep the two dimensions of each antenna paired when interpreting the results.

For each scalar real or complex sample use `abs(b - a) / max(abs(a), abs(b))`, zero for two exact zeros. No averaging over a sweep or dB conversion. Take the maximum over samples and challenges separately for each requested measurement. A request passes when every such maximum is at or below the stated fraction. Record which comparison and sample limits each measurement. Near a null this relative test may be unhelpful. Unrequested measurements have no status.

## Selection

Write `(m,p)` for m times every initial ordinary count and p equal parts across the original voltage span. Each part receives V/p. The conjugate port current is the average center current on those parts. Test candidates `(k,k)` for k from 1 through 4.

| Rule | Compare each candidate with | Maximum distinct solves |
| --- | --- | --- |
| Together | (k+1,k+1) | 5 |
| Separate | (k+1,k), (k,k+1), (k+1,k+1) | 13 |

Return the first passing **candidate**. A comparison mesh needs its own evidence to be eligible. If none passes, warn and return the candidate with the smallest worst requested change among complete comparisons, breaking ties toward fewer segments. If no complete comparison exists, warn and return the earliest usable solve with all requested changes unresolved. An empty usable set is an error. A failed solve, nonfinite result, or nonpositive accepted power cannot supply evidence for a pass. Record all attempts. Invalid user inputs remain errors.

Count one batched call across a sweep as one solve. Reuse common comparisons. Budget 13 calls and 512 segments per mesh for the separate rule. Count the work through the decision for each rule even though we will evaluate all 13 meshes per layout to archive the full search. Halting at higher k tests smaller fractional steps. A pass is local to the comparisons actually made.

## After choices are frozen

For **every** candidate, reconstruct its uniform cuts independently using the low-level wire operator, with a different wire ordering, split spans and scalar frequencies. Compare complex impedance, accepted power and gain to the search calculation. Investigate relative differences over 1e−7 before interpreting any result. This checks assembly and readout with the same underlying kernel.

Keep four additional challenges separate. Use the independent reconstruction for both sides. None of the additional meshes is in either search.

1. **Shift.** Keep counts and the uniform drive. In an ordinary leg of n segments, move each interior boundary from j/n to `(j + 0.2 sin(2πj/n))/n`. Keep endpoints exact. Parallel pairs remain aligned. This changes where the cuts land while preserving the number of unknowns.
2. **Ordinary.** Use (k+2,k).
3. **Drive.** Use (k,k+2).
4. **Finer.** Use (6,6) for every candidate. A common finer comparison may conceal compensation between the ordinary and active cuts. Short segments and unequal lengths stress this solver.

Repeat the criterion for each selected candidate on these challenges. Record passes that miss any additional check, unresolved choices that survive all four, whether another candidate would have survived and how many solves each rule took. Also test the starting choice at the existing selected geometry without reselection. Use the same additional checks. Avoid generalizing these counts to other antennas.

For each uniform candidate in **free space**, use [two sphere integrals](../../docs/design.md#check-the-numerical-result-separately) of orders 24 and 48. Report signed far minus accepted power, the change in integral, and their ratios to accepted power for each frequency. Report the largest absolute relative residual with its sign. Audit conservation independently of the selection. The upper hemisphere above soil does not close the power budget.

These tests can disprove a stability claim on the tested variants. They do not establish physical accuracy or bound the error on a new mesh. Keep the search outside the package until the observed tradeoffs justify a general policy.
