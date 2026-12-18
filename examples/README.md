# Antenna examples

To reproduce the [70 cm Yagi](#trim-a-70-cm-yagi), run `python trim_yagi.py` from this directory. You can also open [the original](yagi-original.nec) and [the trimmed design](yagi-trimmed.nec) in a NEC-2 editor.

The [quarter-wave vertical](vertical.nec) is a complete NEC-2 input file. From this directory, run `nec-neo vertical.nec -o vertical.out` to compute the feed impedance and radiation pattern at 144, 146 and 148 MHz. See the [NEC-2 interface](../docs/worked-examples.md#read-a-nec-2-report-and-its-numerical-results) for access to the numerical results.

Each Python script contains its own antenna and runs with an [installed copy of NEC-Neo](../README.md#install-and-run-the-optimizer). From this directory, run any of the commands below. You can also copy a single script into another project.

| Question | Command |
| --- | --- |
| Can I improve a Yagi while keeping its element spacings? | [`python trim_yagi.py`](trim_yagi.py) |
| How does the match to 50 ohms change across a band? | [`python dipole_sweep.py`](dipole_sweep.py) |
| What size loading coil would tune a short dipole? | [`python tune_loaded_dipole.py`](tune_loaded_dipole.py) |
| What impedance reaches the tuner through a bent line? | [`python routed_doublet.py`](routed_doublet.py) |
| Is a longer Yagi boom worth it? | [`python yagi_spacing.py`](yagi_spacing.py) |
| Can I tune a Yagi for three frequencies at once? | [`python optimize_yagi.py`](optimize_yagi.py) |
| Can I reverse an array's beam without rebuilding the antenna? | [`python restart_array.py`](restart_array.py) |

Geometry uses metres. NEC frequency cards use MHz and the design API uses Hz. The examples use peak voltages and report time-averaged power.

## Trim a 70 cm Yagi

The version on the [front page](../README.md) has three vertical elements in free space. The forward direction is +x, toward the director. Both spacings are 140 mm. The model uses 2 mm diameter, perfectly conducting wires. The central 14 mm of the driven element spans the voltage source. The support and the feed line are absent. A lossless 50 Ω line sets the reference for mismatch.

| Element | Original length | Trimmed length | Remove from each end |
| --- | ---: | ---: | ---: |
| Reflector | 360 mm | 345 mm | 7.5 mm |
| Driven, including the feed | 340 mm | 320 mm | 10 mm |
| Director | 310 mm | 282 mm | 14 mm |

The [Python model](trim_yagi.py) lets PyTorch shorten each element by up to 40 mm in total. The optimizer sees only **420, 435 and 450 MHz**. Each step uses the Galerkin solver on the same 45 segments. L-BFGS maximizes mean forward realized gain in dBi with a quadratic penalty for SWR above 1.8. The penalty leaves room for rounding before the final 2:1 test. A backward pass differentiates the whole calculation, including the mismatch, with respect to all three optimization variables.

Round the three lengths to the nearest millimetre. The script checks both designs with the NEC-2 solver on 69 segments, every 1 MHz from 420 through 450 MHz. The [original](yagi-original.nec) and [trimmed](yagi-trimmed.nec) decks describe those same two antennas. Each requests a full azimuth cut every 5° at each frequency.

| Frequency | Original SWR | Trimmed SWR | Original realized gain | Trimmed realized gain |
| ---: | ---: | ---: | ---: | ---: |
| 420 MHz | 1.81 | 1.83 | 7.91 dBi | 7.08 dBi |
| 435 MHz | 4.93 | 1.08 | 6.24 dBi | 7.47 dBi |
| 450 MHz | 11.44 | 1.85 | 1.93 dBi | 7.31 dBi |

The table uses NEC-Neo’s unrounded results. We also ran both files through [Fortran NEC2DX](../docs/validation.md#a-complete-report-comparison). At every sampled frequency the trimmed antenna meets both targets of **SWR below 2:1** and **at least 7 dBi forward realized gain**. The improvement at the top of the band costs 0.83 dB at 420 MHz.

### Read the plot

NEC reports gain relative to accepted power. To include mismatch, set `ρ = |(Z − 50)/(Z + 50)|` with `Z` in ohms. Then `SWR = (1 + ρ)/(1 − ρ)`. Add `10 log₁₀(1 − ρ²)` to the forward power gain in dBi. The [figure generator](../docs/figures/generate_yagi.py) uses that correction for the sweep and plots field amplitude for equal incident power at 450 MHz. The two patterns share a scale. The white wires show the trimmed geometry at a separate scale.

To see what changes when you can also move the elements, try the [five-variable optimization](#yagi-optimization) on a different Yagi. To explore the effect of height, use the [20 m dipole](../docs/worked-examples.md#raise-a-dipole-over-soil).

## Dipole sweep

Both methods run one parsed NEC deck at 280, 300 and 320 MHz. The `NE` request measures the electric field 10 cm from the feed. The `RP` request looks broadside along +x.

At 300 MHz both methods give **2.18 dBi** broadside, while the standing wave ratio on a 50-ohm line is around **2.4**. Gain uses the power accepted by the antenna. Feed mismatch is a separate consideration.

## Series loading

The 40 cm horizontal dipole sits 25 cm above a perfectly conducting plane. Its capacitive input suggests about **63 nH** of series inductance at 300 MHz. The coil model includes 2 ohms of resistance.

Hold that component fixed while `optimize_mesh` varies the cuts along the arms and across the feed. The initial 21-segment calculation predicts resonance. On the selected 42-segment mesh about **+0.74 ohm** of reactance remains. The 1% target applies to changes in complex impedance and linear gain in the chosen direction.

The antenna accepts 9.0437 mW at the feed. The upper-hemisphere field integral accounts for 8.7165 mW of radiation and the winding resistance dissipates 0.3272 mW.

## Routed doublet

Two bare wires run 100 mm apart from the shack to separate antenna terminals. Both bend at 11 m above soil. The drive is at the shack, so the reported impedance includes the feed line. The two currents can differ in magnitude, allowing the model to capture common-mode radiation.

At 7.1 MHz, splitting each of the 49 segments in two changes the input impedance by about **41 ohms with NEC-2** and **1.2 ohms with Galerkin**. A small change on this layout alone cannot establish accuracy. Move the bend by editing the first argument of `pair(3, 11)` and repeat the comparison.

## Yagi spacing

PyTorch differentiates forward gain with respect to the spacing on both sides of the driven element. Increasing each gap from 20 to 21 cm adds 2 cm to the boom. The local slope predicts a 0.044 dB improvement. Solving again gives only **0.021 dB**, and the front-to-back ratio falls from 10.15 to 9.34 dB.

## Yagi optimization

Start with the same three vertical elements in free space. Vary all three tip-to-tip lengths and the two spacings independently. Keep the wire radius at 1 mm and the feed span at 20 mm.

PyTorch's L-BFGS optimizer maximizes mean forward realized gain in dBi at 290, 300 and 310 MHz. At each frequency, multiply the linear gain toward the director by the fraction of incident power accepted from a lossless 50-ohm line, then convert to dBi.

Galerkin uses 45 fixed segments throughout the search. Check the initial and tuned designs again with 69 segments. On those new cuts the mean rises from **5.86 to 7.78 dBi** with Galerkin and from **5.95 to 7.78 dBi** with NEC-2. The tradeoff shows up at 290 MHz, where the antenna loses about 0.7 dB. The three samples give no guarantee between frequencies.

## Array restart

`WG` saves the two dipoles and their factored matrix at one frequency. Read the file with the same solver that wrote it, then use `GF` for two different drives. Changing the second feed from +90° to −90° swaps the gains along +x and −x. The script checks this symmetry and removes its temporary files when it finishes.
