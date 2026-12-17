# Do the selected designs conserve power?

**The dipole and Yagi scores improve on every mesh. Both antennas radiate a
smaller fraction of their accepted power after selection on every mesh.**
The [check](balance.py) uses the [frozen](evidence/training.csv) start and
selected steps only. No geometry was chosen by its power balance.

For unloaded perfect conductors in free space, [real power conservation](../../compatibility/validation/mesh/laws.md)
requires the integrated far power to equal the signed terminal power. Each
arrow gives the start → selected residual $100(P_\mathrm{far}/P_\mathrm{in}-1)$
in percent. Positive values mean excess radiation. Each Δ compares scores
on the same [mesh](protocol.md#independent-checks). The first mesh number
multiplies ordinary segment counts. The second counts equal drive segments
sharing the same 1 V over the original width.

## Dipole and Yagi at 299.792458 MHz

| Mesh | Dipole Δ score | Dipole residual (%) | Yagi Δ gain | Yagi residual (%) |
|---|---:|---:|---:|---:|
| 1 / 1 | +0.13996 | −0.07985 → −0.68961 | +2.15288 | −0.08965 → −0.09101 |
| 2 / 1 | +0.15129 | −6.00247 → −6.42661 | +1.96983 | −6.05246 → −6.05309 |
| 4 / 1 | +0.15889 | −10.18604 → −10.49610 | +1.84301 | −10.27458 → −10.27502 |
| 2 / 2 | +0.14508 | −0.01898 → −0.41264 | +2.09631 | −0.02166 → −0.02200 |
| 4 / 4 | +0.14818 | −0.00357 → −0.26741 | +2.05400 | −0.00445 → −0.00455 |

The dipole score is the negative reflected power fraction into 50 Ω.
On the training mesh, step 27 reduces the reflected fraction
from 17.17% to 3.18%. Its power residual goes from −3.565 to −48.228 µW.
For the Yagi at step 25 the deficit shrinks in watts, from 4.145 to
1.623 µW, as accepted power falls from 4.623 to 1.784 mW.

At 4× the selected Yagi's linear gain along +x is 8.3390 with one drive
segment and 9.2935 with four. Divide each gain by its own far/accepted
power ratio to obtain directivity in that direction, 9.293961 and 9.293957.
Almost the entire gain difference tracks the power imbalance. The directivity
comparison isolates one direction and leaves the original scores intact.

## Free-space copy of the routed doublet

Step 13 was chosen [over GN 0 soil](evidence/transfer.csv). Removing the soil
changes the fields and currents. These are new free-space solves at both
geometries. The table gives the change in mean linear gain at azimuth 60°,
elevation 15° and the separate power residuals. **The GN 0 power balance
remains unknown.** It would require accounting for power entering the ground.

| Mesh | Δ mean gain | 7.1 MHz (%) | 14.2 MHz (%) | 28.4 MHz (%) |
|---|---:|---:|---:|---:|
| 1 / 1 | +0.03316 | +20.97 → +22.23 | +22.75 → +22.43 | +23.74 → +23.40 |
| 2 / 1 | +0.02379 | +7.84 → +8.39 | +9.01 → +8.46 | +9.28 → +8.73 |
| 4 / 1 | +0.01780 | −1.13 → −1.39 | −0.79 → −1.41 | −0.70 → −1.33 |
| 2 / 2 | +0.02456 | +11.33 → +11.90 | +12.54 → +11.97 | +12.83 → +12.26 |
| 4 / 4 | +0.01879 | +4.23 → +3.96 | +4.60 → +3.95 | +4.70 → +4.04 |

At 4× splitting the drive changes the sign at all three frequencies and
both geometries. The [earlier drive study](../../compatibility/validation/mesh/drive.md)
found a similar reversal on a centered doublet and showed how local errors
can cancel. Keep the 4× meshes as short-segment stress tests.

## Numerical check

Across [50 measurements](evidence/balance.csv), raising the
[far-field integration order](diagnostics.md) from 24 to 48 on the same
solved currents changed power by at most 2.35 × 10⁻¹⁷ W. The smallest absolute
residual was 7.20 × 10⁻⁸ W. Angular sampling looks stable here. These checks
cannot establish physical accuracy or select a mesh.

From the repository root, regenerate the measurements and check them
against [independently rebuilt models](rebuild.py) at order 24.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=$(mktemp -d)
.venv/bin/python -m experiments.design.balance > "$out/balance.csv"
cmp "$out/balance.csv" experiments/design/evidence/balance.csv
.venv/bin/python -m unittest tests.test_design_balance
```
