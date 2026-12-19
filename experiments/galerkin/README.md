# Can a different wire equation make the mesh matter less?

**Yes for the position of the cuts, with a separate problem at the wire ends.** On the same dipole, moving a cut beside each terminal changed impedance by **3.33%** with center testing and **0.0010%** with Galerkin testing. The latter integrates the field error against each function used to represent current. Both calculations used the same NEC-2 current functions and the same reduced wire kernel.

**Power balance can give false reassurance.** On the doublet where [both historical Fortran controls](../../compatibility/validation/evidence/ladder.csv) reported 162.072% radiated power relative to input, integrated testing brought the total to within 1 pW of balance. A passive region around the upper bends still produced an apparent **61 µW** out of **179 µW** supplied. Other parts of the model canceled that discrepancy.

![Left, calculated reactance crosses the cylinder reference as passive counts increase. Right, 60.8 µW of outward power at the upper bends is offset by a deficit elsewhere.](mesh.png)

The figure shows two free-space problems with the original current representation. The dashed line is a separately solved open cylindrical sheet. The bars show the apparent power surplus at the upper bends, the drive box after subtracting input, and the remainder inferred from their sum and the far field. [Source data](evidence/primary.csv) · [Local flux](flux.md) · [Plot code](figure.py)

This **checkout-only research study** retains its original [field integral](sinusoidal.py) so the center and integrated tests use the same equation. The fixtures are public examples or constructed controls. We used no personal deck. The [protocol](protocol.md) distinguishes the initial comparisons from follow-ups prompted by the results. These are repeated calculations on familiar antennas.

The [wire integration study](../integration/README.md) tests the [analytical rule now in Galerkin](../integration/paths.md) on close parallel wires, bends and the 14-element Yagi. It includes [independent reference matrices and derivatives](../integration/reference.md).

## What changed in the dipole calculation?

We kept the [0.5 m dipole](../../benchmarks/models/half.nec), 1 mm radius, centered 0.5/21 m driven interval and uniform 1 V peak drive. The wire is continuous through the drive. In **24/3**, each passive arm has 24 segments and the drive has three. Moving a cut halves the nearest segment and gives the length to its neighbor on each arm. The total count stays fixed.

The [historical result](../../docs/wire-review.md#when-does-a-small-change-mislead) uses center currents. We reproduced changes of 1.817% going from 24/3 to 32/3, 2.618% to 37/3, and 3.333% moving the cuts beside the drive. For the comparison below we use the mean current that gives the work of the imposed field. Percent changes use the larger impedance magnitude as denominator.

| At 299.792458 MHz | 24/3 impedance (Ω) | To 32/3 | To 37/3 | Move by drive | Move by tips |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original solve, work port | 84.001 + j48.916 | 1.816% | 2.617% | 3.332% | 1.236% |
| Accurate center testing | 84.002 + j48.917 | 1.816% | 2.617% | 3.332% | 1.236% |
| Same current functions, Galerkin | 85.151 + j49.840 | 0.257% | 0.375% | 0.0010% | 0.529% |
| Linear current, Galerkin | 84.336 + j47.170 | 0.483% | 0.709% | 0.0103% | 1.058% |
| Linear current, cylindrical kernel | 84.250 + j46.887 | 0.438% | 0.636% | 0.0096% | 0.916% |

The first three rows isolate the effects of accurate point integration and changing the tests. The fourth changes the basis and forces current to zero at the open tips. The last compares kernels with those choices held fixed. The [matched sinusoidal study](rims.md) separates the tip condition too.

### Does a steadier result get closer to a reference?

For a [separate spectral calculation](reference.md) of the open cylinder the answer at this frequency is **85.01334 + j49.35753 Ω**. We evaluated the fields independently at broadside and 45°. Below, signed errors are calculation minus reference. Field errors use the complex vector, including phase, for a 1 V drive.

| Uniform 24/3 | ΔR (Ω) | ΔX (Ω) | Broadside field error | 45° field error | Broadside gain change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Center | −1.012 | −0.441 | 1.165% | 1.164% | +0.05441 dB |
| Galerkin, NEC functions | +0.138 | +0.482 | 0.460% | 0.468% | +0.00049 dB |
| Galerkin, linear current | −0.678 | −2.187 | 2.139% | 2.183% | −0.00233 dB |
| Linear current on cylinder | −0.763 | −2.470 | 2.422% | 2.471% | −0.00264 dB |

* **Seven of seven** frequencies met the [initial screen](compare.py) at 24/3. Galerkin with NEC functions reduced the 24-to-37 difference by at least 4.78×, reduced the drive-cut change by at least 97×, and gave a smaller complex impedance error. We sampled 275, 285, 299.792458, 525, 550, 575 and 600 MHz, bracketing resonance and antiresonance.
* The absolute **reactance** error grew at four of those points, including the one in the table. At **128/12**, center testing was closer in complex impedance at **all seven**. At 299.792458 MHz the respective errors were 1.476 and 1.650 Ω. The reduced equation and cylinder have different interactions and end conditions. A crossing can look like convergence.
* Even the coarse, eight-mode spectral solve balanced power to about $10^{-14}$ relative at 550 MHz. It predicted **+365 Ω** of reactance. The 1024-mode answer was **−39 Ω**.

## What helped at the ends?

The most accurate straight-dipole result we found combined **integrated testing, continuous sinusoidal currents that go to zero at the rims, cylindrical interactions and shorter intervals near the open tips**. Place each passive cut a fraction $(i/n)^2$ of the arm length from the tip. This changes no physical endpoint. We chose this follow-up after seeing the sensitivity to the outermost intervals.

At 24/3 and 299.792458 MHz, changing only the linear cylinder's cuts reduced its impedance error from 2.585 to 0.305 Ω. Reversing that distribution toward the drive raised the error to 3.780 Ω. Changing the approximation to sinusoidal on the tip-graded mesh gave **0.081 Ω** with one more unknown. Forcing zero tip current alone on the original reduced Galerkin calculation increased the uniform-mesh error from 0.501 to 1.021 Ω.

| Worst relative error over seven frequencies on the tip-graded dipole | 24/3 | 64/6 |
| --- | ---: | ---: |
| Linear current, reduced kernel, impedance | 1.86% | 3.84% |
| Linear current, cylindrical kernel, impedance | 2.12% | 0.336% |
| Sinusoidal current, cylindrical kernel, impedance | **0.281%** | **0.0522%** |
| Same sinusoidal cylinder, larger of the two field errors | 0.108% | 0.0152% |

At the higher frequencies, resolving the drive mattered too. With 64 segments per arm on the tip-graded linear cylinder, going from three to six drive pieces reduced the worst impedance error from 1.057% to 0.336%. The [full results](rims.md#how-far-does-the-graded-result-extend) include signed errors and limits on the reference resolution.

### The parallel pair is a harder control

On the [two wires 10 mm apart](../../benchmarks/models/parallel_lines.nec) the [independent cylindrical calculation](pair_reference.md) gives **0.30782 + j9.30002 Ω**. Opposing fields leave just 0.209% of the sum of the two separate radiation powers. At 40/4 the linear cylinder missed by 1.459 Ω with uniform cuts and 0.096 Ω with cuts concentrated at the tips of both wires. At 128/12 the latter error was 0.0071 Ω, with 0.0052% broadside and 0.111% oblique complex field errors.

With the reduced kernel those short intervals led to [alternating currents](evidence/tips.csv). At the first four interior joints the imaginary currents were −3.39, +3.76, −2.26 and +0.93 A. The maximum amplitude was **3.77 A** at a joint and **1.70 A** at a segment center. The matched cylindrical calculation peaked at 0.108 A. Both cylindrical calculations restrict current to an azimuthally uniform axial component. The reference cannot resolve the effects of current crowding around these wires.

## What carries over to bends and a two-wire feeder?

For the [right-angle bend](../../benchmarks/models/bend.nec) and [explicit doublet](../../compatibility/validation/evidence/doublet.nec) we compared testing in the reduced equation. We have no independently validated cylindrical joint. The doublet has two 10 m arms, two 14 m feeder wires and a driven bridge at the shack. There is no upper bridge or ground. The table uses accurate center testing and Galerkin on the same NEC functions.

| Fixed physical drive, change in impedance | Center | Galerkin |
| --- | ---: | ---: |
| Bend, fourfold passive refinement | 8.87% | 2.76% |
| Bend, split the drive into four on that refined mesh | 9.12% | 0.0018% |
| 10 cm doublet, 49 to 193 segments with one driven interval | 7.34% | 0.153% |
| 5 cm doublet, 25 to 193 segments with one driven interval | 11.60% | 0.333% |
| 5 cm doublet, 25 segments, move cuts at the shack | 0.081% | 0.00045% |
| Same, move cuts at the upper bends | 2.63% | 0.0356% |

On the 25-segment case, input impedance moved from 203.30 − j919.51 Ω to 360.41 − j936.87 Ω and broadside gain from 4.22 to 2.12 dBi when the tests changed. At 193 segments the two impedances were 315.89 − j946.34 and 358.55 − j934.09 Ω. **The spread fell. The correct physical answer is still unknown.**

Two local checks explain the caution.

* With the coarse Galerkin solution, shifting cuts at the upper bends reduced the [passive box discrepancy](flux.md) by 22–67% depending on the box size, despite the 0.0356% impedance change. Moving only the shack cuts barely affected that box.
* Sampling twice per segment suggested a smaller electric field residual. Integrating its squared magnitude along the wires instead gave **0.689 → 0.695 V/m RMS**. Six of seven [full-length checks](evidence/integrated.csv) increased. Galerkin cancels residual work, which weights the field by current. It need not minimize the field magnitude.

## Decision

Keep NEC-2 behavior available unchanged and keep mesh selection separate from the solve. For straight wires the matched, zero-tip cylindrical calculation is the best candidate for further study. For the doublet, use the **upper bends** as the next validation target. Specify a physical bend radius and source, then compare with an independently refined conducting surface that allows current around the circumference. Check impedance, complex pattern, flux through several regions and design derivatives under separate changes to the mesh. Agreement with the straight-cylinder calculations alone cannot justify switching the backend.

The [derivative and cost study](sensitivity.md) covers optimization. The [methods and reproduction guide](methods.md) includes the solver definitions, raw tables, precision checks and commands.

The [follow-up on bends and junctions](../bends/README.md) carries out this comparison on specified rounded conductors. It also checks an asymmetric feeder, a three-way junction, a [second surface discretization](../bends/triangles.md) and the effect of moving a [local measurement boundary](../bends/transition.md). The sharp-corner results above retain their original meaning.
