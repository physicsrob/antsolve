# Can we trust a design change after remeshing?

This is a prototype of the [physical design proposal](../../compatibility/validation/mesh/design.md) on the unmodified NEC-2 kernel. Freeze the tasks and judging procedure before any optimization run. These antennas and earlier sensitivity results are familiar. The test concerns decisions made with this solver. Even agreement across meshes and Fortran implementations cannot establish accuracy for a physical antenna.

## Design tasks

Dimensions are in metres. All wires have 0.001 m radius. A peak 1 V drive is placed across two terminals with fixed physical separation. Each task maximizes a scalar score. The chosen bounds, directions and equal frequency weights are experimental choices, independent of any user's station.

| Antenna | Start | Allowed dimensions | Score |
|---|---|---|---|
| [Dipole](../../benchmarks/models/half.nec) | 0.50 m total | 0.42–0.56 m | Negative reflected power fraction into 50 Ω, −abs((Z − 50)/(Z + 50))² at 299.792458 MHz in free space |
| [Three-element Yagi](../../benchmarks/models/yagi.nec) | Reflector 0.52, director 0.45, adjacent spacing 0.20 | 0.49–0.56, 0.40–0.48, 0.12–0.28 respectively | Linear power gain along +x at 299.792458 MHz in free space |
| [Routed doublet](../../compatibility/validation/mesh/route.py) | 10 m arms, guide x = 3 | 8–10 m per arm and x = 1–5 m | Mean linear power gain at azimuth 60°, elevation 15° across 7.1, 14.2 and 28.4 MHz over GN 0 soil with relative permittivity 13 and conductivity 0.005 S/m |

Hold the dipole drive width at 0.50/21 m and the Yagi driven element at 0.49 m with width 0.49/21 m. The Yagi reflector stays at x = 0. On the doublet, hold both shack terminals and upper joints fixed, move both guides together and vary the arms equally. The route length is free to change. The drive runs from minus to plus across the lower 0.10 m gap. A direction on a cut stays fixed even if a stronger lobe moves. The doublet has no tuner loss or match objective.

## Optimization mesh and search

Use the existing double-precision CPU PyTorch kernel. Divide the two dipole halves outside the drive into 10 pieces each. Use 21 on each passive Yagi element and 10 on each side of the drive. For the doublet use 9 and 5 pieces on successive feeder legs on both sides, and 10 on each arm. Use one driving span. Freeze counts, incidence, polarity and cut fractions throughout a search. All geometry updates go through the new experimental API.

Apply 30 steps of Adam ascent, with initial geometry as origin and half the physical range as scale in each coordinate. Use learning rate 0.08, betas 0.9 and 0.999, epsilon 1e-8, no weight decay. Project into the box after each update. Save steps 0 through 30 and select the earliest highest score, including the original design. Stop on a nonfinite evaluation or derivative or nonpositive total accepted power. Keep all three trajectories fixed in Git before evaluating any alternative mesh. No tuning on the evaluations.

## Independent checks

1. **Compare the same physical moves.** Independently reconstruct each recorded geometry with ordinary wire models using the established kernel directly. Evaluate all 31 steps on the original mesh, then at 2× and 4× on all ordinary spans. At each factor test both a single intact drive and a drive split into that many equally excited children over the same extent. In the latter case V/k per child preserves V per unit length. Refer current to the 1 V source by averaging the child center currents. Keep those two source representations separate. The 4× cases include short-segment stress tests as in the [drive study](../../compatibility/validation/mesh/drive.md).
2. **Judge the direction first.** Compare first step and selected design against that mesh's own baseline. Record signed changes, the best step along the same path on each comparison mesh, and its advantage over the selected design. Report actual scores. Values within 1e-10 times max(1, both absolute scores) count as numerical ties for direction only. A reversal is a finding. Track impedance, signed input power, and free-space power balance separately. Do not equate improved score with better energy conservation.
3. **Check differentiation separately.** At start and selected design compare PyTorch derivatives with central differences of the independent rebuild on the same mesh. Use 0.0001 and 0.00005 times the corresponding parameter range on either side, including just outside the search box at a limit. Compare the actual first move to the local slope at the start. Record cross-mesh changes of slope. A correct derivative on one mesh can still suggest a poor change on another.
4. **Check historical behavior.** For original, first and selected designs generate equivalent decks directly, independent of the physical API. Use both pinned Fortran programs for the three tasks with the same drive and mesh variants. Compare same-byte candidate and historical listings using the established criteria. Preserve discrepancies and distinguish agreement with NEC-2 from evidence of physical accuracy.

Hold back all comparisons from training. Only existing examples and ground parameters are used. Keep measurements, transfer failures and proposed API decisions outside the compatibility score.
