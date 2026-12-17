# Follow-up experiment on source representation

This exploratory control was specified **after** the [primary trial](protocol.md). When the driven segment stayed intact, dividing the surrounding wire into progressively shorter pieces left large deficits even on the straight dipole. Does that reflect a change in the relative length of the source segment? Can it be explained just by sampling its current at one point?

Use the original meshes and factors 2, 3 and 4 on the five fixtures. Compare the following numerical representations. All use ordinary NEC-2 voltages with the same polarity. Retain the original physics and 1 V normalization.

* **Single span.** Repeat the fixed source sequence from the primary trial.
* **Distributed.** Split the original driven region as well. Apply 1/k volts on each of its k children. This preserves the total integrated impressed voltage and the field per unit length used in the right-hand side. There are k tests over that region. This is a different discrete source representation. Keep the parallel neighbor aligned, including across the center.
* **Narrow.** At factor 3 only, use the distributed mesh but place the entire voltage on the middle child. This changes the drive width. The same centers and matrix separate the effect of changing the excitation from a change of geometry.

Report the sum of terminal powers, the far-field integral and real flux from the same source box as before. For the real in-phase voltages the effective current referred to 1 V is the voltage-weighted mean of the source currents. Separately integrate the continuous axial current over each excited segment with constant impressed field there. The mean current of a segment of electrical length L in wavelengths is a + c sin(πL)/(πL). Compare this hypothetical work integral with the center-sampled port convention. Do not substitute it for the historical power. No claim about a physical gap, tuner, optimal subdivision or absolute impedance accuracy follows from these comparisons.

## Same impressed extent, different discrete answer

The [40 solves](evidence/drive.csv) use the existing wire basis and ordinary kernel. The table gives signed $100(P_\mathrm{far}/P_\mathrm{in}-1)$ in percentage points. At a given factor the distributed mesh adds $k-1$ unknowns on the source, and on the parallel pair also adds $k-1$ on the opposing passive segment. The original model and the narrow control each have one driven segment.

| Fixture | Original | 2× single | 2× distributed | 3× single | 3× distributed | 3× narrow | 4× single | 4× distributed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Straight dipole | −0.0799 | −6.0025 | −0.0190 | −8.6093 | −0.0076 | −0.0076 | −10.1860 | −0.0036 |
| Bend | −3.6582 | −7.2809 | −2.0106 | −8.9507 | −1.4127 | +0.9013 | −10.1101 | −1.0875 |
| Parallel wires | −0.0846 | −6.0494 | −0.0200 | −8.7614 | −0.0080 | −0.0080 | −10.3837 | −0.0039 |
| Doublet | +22.8233 | +9.2096 | +12.7452 | +2.7842 | +7.5402 | +0.8559 | −0.6310 | +4.7621 |
| Yagi | −0.0897 | −6.0525 | −0.0217 | −8.6823 | −0.0089 | −0.0089 | −10.2746 | −0.0045 |

**The dipole's 10% deficit comes primarily from the field between test points.** With a single source at 4×, the center convention gives 3926.518 µW. The hypothetical work integral gives 3923.204 µW. Far radiation is 3526.561 µW. The difference of 3.314 µW between the two source conventions explains very little of the 399.957 µW deficit. The [independent line-work calculation](theory.md#what-the-integrals-show) accounts for −396.675 µW from variation between test points. Splitting the source changes the basis, test points and reconstructed currents. The large driven and passive terms nearly cancel again.

**The doublet is a counterexample to a universal fix.** The single 4× result looks close to unity. The source box passes on 3.322% less power than the terminals supply and the rest contributes +2.691% of input. With the distributed drive these two terms become +1.925% and +2.837%. Even with the 3× matrix held fixed, narrowing the drive moves the effective impedance from 319.11 − j1068.65 Ω to 333.57 − j1129.20 Ω, a distance of 62.25 Ω. The narrow source changes the excitation. Neither value has a physical reference here.

Use the [source box](regions.py) at its declared physical size. Across all 40 trials changing the surface order from 8 to 16 moves the source residual by up to 0.017 percentage points. Small residuals can depend on both field integration and box placement, as the [nested boxes](cuts.md) show. The 4× runs on the four roughly 300 MHz examples probe short segments relative to radius. At 3× and 4× the subdivided doublet bridge has segments shorter than 0.001 wavelength. Treat these as stress tests in light of the [NEC-2 guide, §II.1](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=11). The contrast on the dipole is already evident at 2× with lengths above 11 radii and above 0.01 wavelength.

## Impedance, field transfer and pattern shape

The registered [comparison](protocol.md) uses the single-span drive as its reference. The [sensitivity check](sensitivity.py) repeats it using a distributed drive on the comparison mesh only. At the original frequency there are 19 distinct nominated meshes because both methods choose the same single split for the parallel wires. A negative change in a distance means the split comes closer to that comparison model.

* With single-span comparisons at 3× and 4×, 18 of the 19 nominations move both impedance and complex field closer. This includes the worst power-balance choices.
* Switching the 4× comparison from single to distributed reverses the sign of the apparent improvement for 6 of 19 impedance distances and 9 of 19 field distances. Switching from 3× to 4× within the distributed series also reverses two impedance decisions.
* At the same voltage the [field distance](evidence/sensitivity.csv) retains changes in overall level and phase. Also fit one complex scale $c=\langle E,E_r\rangle / \langle E,E\rangle$ across both polarizations and the whole sphere with a conjugate-linear first argument and solid-angle weights. The residual $\|cE-E_r\|/\|E_r\|$ isolates changes in relative shape and polarization. This extra readout does not replace the registered one.

For the straight dipole the following distances describe the same split next to the source, group 10.

| 4× comparison | Impedance distance before → after | Complex field distance at 1 V | Shape residual |
|---|---:|---:|---:|
| Single | 12.650 → 6.684 Ω | 12.554% → 6.097% | 0.03054% → 0.03062% |
| Distributed | 2.030 → 4.963 Ω | 1.749% → 4.953% | 0.03050% → 0.03058% |

Changing the representation of the drive in the comparison model can change the apparent direction of progress. Keep the drive extent, voltage distribution and power convention with every mesh, and check the [optimization derivative](design.md#checks-with-todays-kernel) again after a mesh change.

## Historical check

For all 40 drive cases and 19 distinct nominated meshes the [replay](replay.py) generated a free-field and a fixed-column deck. The executable hashes are pinned to [NEC2DX](../../fortran/README.md) and the [1981 reconstruction](../../printed/README.md). Each candidate received the same bytes as its reference. Free records use up to 14 significant digits. Fixed real fields fit in ten columns, so their representation can differ slightly. The [record](evidence/replay.csv) preserves input SHA-256 values and both average gains as percentages of unity.

All 118 comparisons passed the [existing criteria](../../acceptance/criteria.md). Printed accepted powers and average gains agreed within each pair. Four out of 225,396 printed numerical fields differed, two current entries on each profile for the narrow 3× parallel case. These were last-place differences in rows 4 and 60. The native 2° full-sphere RP averages differ from the unrounded order-24 integral on the model by at most 0.00933 percentage points. Both historical codes print 100% efficiency from their separate loss budget throughout. This confirms the behavior of these generated inputs only.
