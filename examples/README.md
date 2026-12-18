# Antenna examples

The [quarter-wave vertical](vertical.nec) is a complete NEC-2 input file. From this directory, run `nec-neo vertical.nec -o vertical.out` to compute the feed impedance and radiation pattern at 144, 146 and 148 MHz. See the [NEC-2 interface](../README.md#the-nec-2-interface) for access to the numerical results.

Each Python script contains its own antenna and runs with an [installed copy of NEC-Neo](../README.md#install). From this directory, run any of the commands below. You can also copy a single script into another project.

| Question | Command |
| --- | --- |
| How does the match to 50 ohms change across a band? | [`python dipole_sweep.py`](dipole_sweep.py) |
| What size loading coil would tune a short dipole? | [`python tune_loaded_dipole.py`](tune_loaded_dipole.py) |
| What impedance reaches the tuner through a bent line? | [`python routed_doublet.py`](routed_doublet.py) |
| Is a longer Yagi boom worth it? | [`python yagi_spacing.py`](yagi_spacing.py) |
| Can I tune a Yagi for three frequencies at once? | [`python optimize_yagi.py`](optimize_yagi.py) |
| Can I reverse an array's beam without rebuilding the antenna? | [`python restart_array.py`](restart_array.py) |

Geometry uses metres. NEC frequency cards use MHz and the design API uses Hz. The examples use peak voltages and report time-averaged power.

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
