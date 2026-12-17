# Which network produced these currents?

**A complete NEC-2 listing can show a transmission line that the solve did not use.** The [13-card example](wave.nec) gives the same result in the [reconstructed 1981 program](../printed/README.md) and [NEC2DX with the fixed reader](../lineage/README.md). Track the open card group, current network definitions, active network factorization, structure factorization and most recent currents separately. Keep this behavior visible as a compatibility decision.

Two parallel 0.5 m dipoles sit 0.35 m apart in free space. Each has seven segments and a 1 mm radius. A linear plane wave illuminates both at 299.8 MHz. A reciprocal two-port (`NT`) connects the centers, segments 4 and 11. After the first execution, `TL` adds a straight 50 Ω line across the same terminals. The next `EX` changes the incidence angle. The final `FR` repeats the same frequency explicitly.

| Trigger | Incidence θ | Definitions printed | Current on segment 4 | Matching independent run |
| --- | ---: | --- | --- | --- |
| 3, `XQ 1` | 50° | NT | 0.99660 mA at 131.219° | Initial solve |
| 6, `XQ` | 70° | NT and TL | 1.5771 mA at 127.425° | `wave_nt` |
| 8, `XQ` | 70° | NT and TL | 1.1215 mA at 167.600° | `wave_both` |

Both terminal rows and **all 14 printed current rows** match the indicated fresh controls. A [separate circuit check](balance.py) uses the terminal voltages and currents without consulting the network labels. At trigger 6, the worst node mismatch is **4.982 mA** under NT + TL and **2.737 nA** under NT alone.

## Why the listing and the solution diverge

1. [MAIN MA433–457](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=30) preserves the open network group (`IFLOW=6`) through `XQ 1`. A blank `XQ` ends that group. Consequently [MA321–345](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=29) appends the line without clearing `NTSOL`.
2. [MA275–317](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=28) requests fresh currents. A change from one plane wave to another preserves `NTSOL`. [MA586–612](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=33) prints the updated network list before calling `NETWK`.
3. [NETWK NT26](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=262) jumps to [NT218](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=265), skipping the asymmetry calculation and network factorization. It reuses the earlier network equations for the new incident wave. The missing asymmetry diagnostic is corroborating evidence. All `EX` cards here request it.
4. Repeating `FR` forces a structure rebuild and [MA554](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=32) clears `NTSOL`. Two controls refresh the network **without another structure fill**. `reload` reissues NT and TL after the second EX. `change_kind` switches to voltage excitation and back. Both reproduce `wave_both`. In `replace`, a blank first XQ makes TL replace NT and the second solve matches `wave_tl`.

The corresponding lines in the restored `nec2dx-bz/nec2dx.f` are 524–526, 399–405, 362–381, 715–741, 6190, 6377–6382 and 683. These observations concern the pinned builds and fixtures. The historical source depends on retaining local network state between calls.

## Other distinguishing programs

The [generator](__init__.py) contains 20 programs. Each build produces 24 structure fills, 37 current tables, 66 terminal rows and seven patterns with 457 directions. The [event traces](reference.jsonl) agree except for four asymmetry diagnostics on the repeated sweep.

* `pending` inserts TL after `XQ 1` with a voltage source. The subsequent `RP` reprints the earlier 65° sample, −10.22 dB. Fresh NT + TL gives −2.44 dB. The next voltage change activates both networks.
* `drive` uses one structure fill for three solves. Doubling the voltage at segment 4 quadruples printed input power from 0.02824 to 0.11296 W. Feed impedance stays at 16.0624 − j5.13721 Ω. Moving the drive to segment 11 gives 20.2517 − j5.61022 Ω. The driven terminal prints last. Keep its wire current distinct from the source current.
* Reversing NT/TL, inserting PT and PQ between them, or specifying the absolute ports and 0.35 m length gives the same driven solution as `mixed`. The crossed line changes the impedance to 25.589 + j3.37519 Ω.
* Either `NT` or `TL` with I2 = −1 after blank XQ removes the entire mixed group. Both reproduce `unconnected`. In `stop`, the same TL cancellation after `XQ 1` encounters an open group. [ISEGNO](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=226) rejects the negative ordinal with a message about zero. Both processes exit with status zero after one good solution, before the final XQ, EN or runtime trailer.
* `sweep` gives 200, 250, 250, 200 and 250 MHz. The middle EX reuses the last structure. Repeating FR restarts the sweep. The repeated 200 MHz admittance asymmetry moves from zero to 2.835 × 10⁻¹⁵ in the reconstruction and stays zero in NEC2DX. [MA470–494](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=31) scales the previous geometry by a ratio. NEC2DX lines 554–611 scale a saved copy. The measured terminal and current rows still agree.

**Capacity caveat.** [NT21](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=262) reserves only ten values for `VSRC`. [NT147 and NT174](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=264) store each distinct voltage-driven network terminal before checking the combined limit of 30. NEC2DX line 6183 reserves 30. Retain a separate limit of ten driven network terminals for the reconstruction. These probes have at most one and never exercise unsafe bounds.

## Check or repeat

```sh
python3 -B -S -m compatibility.lifetimes.balance
python3 -m unittest tests.test_lifetimes
python3 -m compatibility.lifetimes.replay --printed .build/printed \
  --control .build/compatibility/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/lifetimes --check
```

The [replay](replay.py) requires both trusted builds, NumPy and a fresh directory. It verifies executable digests and runs identical fixed-column inputs with isolated files and a five-second limit per process. [Trace extraction](trace.py) checks card echoes and stores trigger numbers, frequencies, source and terminal rows, both center currents, asymmetry and power values. Table digests cover compact JSON of complete numeric rows. Listing digests omit timing records. A matrix event is the printed fill/factor timing record.

To check that the diagnostic itself has no effect on the witness, set the fourth integer on both EX cards of [wave.nec](wave.nec) to zero in a separate copy and run each binary in a fresh directory. This control removes all asymmetry lines. All three current tables stayed identical in both builds. The 20 scored inputs retain the diagnostic.

The offline balance check tests five hypotheses, NT, straight TL, crossed TL, NT + straight and NT + crossed. At each port evaluate `I_wire + Y V − I_source` using the reported terminal rows and zero external current for plane waves. Add admittances for parallel branches. [NETWK NT110–120](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=263) specifies the line terms. Propagate half a last printed digit per real or imaginary part through the sum using the triangle inequality. Each of the 33 network solutions per build has exactly one consistent hypothesis within that rounding allowance. Two disagree with the displayed definitions, both at card 6 in programs sharing the same prefix. This tests the recorded circuit equations at printed precision. It leaves the electromagnetic solver and candidate unchanged.
