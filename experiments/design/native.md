# Did the historical programs see the same improvements?

**Yes, for the first and selected moves on all five meshes.** The [replay](native.py) covers the start, step 1 and the frozen selections at steps 27 (dipole), 25 (Yagi) and 13 (doublet). Each of the two historical programs gives 30 positive score changes against its own mesh baselines. For the doublet's small first move, the printed fields resolve a direction that the two-decimal gain column alone leaves uncertain.

## Same input bytes

The [direct reconstruction](rebuild.py) supplies the wires and excitations separately from the experimental API. Each program and the candidate receive identical bytes within a pair. There are 75 pairs per program, including a separate run at each of the doublet's three frequencies. The candidate reads the [1981 reconstruction](../../compatibility/printed/README.md) decks as `fixed-bz` and [NEC2DX](../../compatibility/fortran/README.md) decks as `free`. We used up to 11 significant digits in free fields so the longest Yagi wire cards fit 80 columns. The replay checks both GNU Fortran executable hashes before running the bounded cases in fresh directories.

All 150 pairs passed the unchanged [comparison criteria](../../compatibility/acceptance/criteria.md). All 270 source rows, 150 budgets and 120 requested pattern samples matched within pairs. Three of 399,396 compared fields differed, each by one printed increment.

| Design | Mesh and drive | Program | Segment current | Fortran (A) | Candidate (A) |
|---|---|---|---|---:|---:|
| Yagi start | 4× intact | NEC2DX | 92, imaginary | −0.0046783 | −0.0046782 |
| Doublet selection, 14.2 MHz | 4× split | Both | 31, real | −0.000099898 | −0.000099897 |

The [record](evidence/native.csv) includes deck and untimed listing hashes. The hashes retain the program banners. Each row also carries the corresponding [direct result](evidence/transfer.csv) at the original dimensions. These development checks sit outside the compatibility score and establish behavior only for these inputs. They leave physical accuracy and mesh convergence open.

## Port and objective reconstruction

The signed source powers sum to accepted power. Dividing 1 V by the mean of the printed complex currents gives the effective impedance. The `currents_A` and `powers_W` cells retain the individual values in source order. The five-significant-digit `budget_W` is a separate reading from the input power budget. All accepted powers are positive.

* Across 150 runs, the largest absolute and relative differences from direct summed source power were 7.97 nW and 4.14 parts per million. The largest complex impedance distance was 1.17 mΩ.
* Five effective current components differ from the direct result by more than rounding the printed currents alone can explain. Each is an imaginary component at the selected dipole length in fixed columns. The tips at ±0.236206323537398 m become −0.23620632 and +0.236206324 m, and the drive edges round too. The observed offsets are 0.98–1.37 nA. Rebuilding from the encoded endpoints brings all five within the 0.5 nA display allowance.
* For the dipole, the largest absolute difference in negative reflected fraction is 4.77 × 10⁻⁷. For the Yagi and doublet, all 120 printed total gains match the direct gains rounded to 0.01 dB. The [protocol](protocol.md) uses a single direction, with NEC angles (θ, φ) of (90°, 0°) for the Yagi and (75°, 60°) for the doublet. The doublet uses GN 0 with εᵣ = 13 and conductivity 0.005 S/m. The `metric` column converts the requested total gain to linear power before `score` averages across frequencies.

## Can the listing resolve the doublet's first move?

Varying each printed gain by half its last digit (±0.005 dB) allows either sign on every doublet first move. A second calculation uses the six-significant-digit far-field magnitudes and terminal powers in the same listing. With NEC-2 constants, the gain is

$$
G = \frac{6.283185308\, (|rE_\theta|^2 + |rE_\phi|^2)}
               {376.73\,\sum_j P_j}.
$$

For a lower bound, decrease both magnitudes and increase every source power by half their respective last digits. Reverse the changes for the upper bound. Average the three linear gains and subtract the opposite bound at step 0. Both profiles give the following results to the precision shown. The intervals describe display rounding only. Their endpoints round outward.

| Mesh and drive | Step 1 change from printed dB | Change from fields and powers, lower to upper | Direct change |
|---|---:|---:|---:|
| 1× intact | +0.005660 | +0.004976 to +0.005033 | +0.005001 |
| 2× intact | +0.001808 | +0.003612 to +0.003655 | +0.003630 |
| 4× intact | +0.005218 | +0.003731 to +0.003773 | +0.003758 |
| 2× split | +0.002798 | +0.003727 to +0.003773 | +0.003748 |
| 4× split | +0.005502 | +0.003935 to +0.003988 | +0.003962 |

The [tests](../../tests/test_design_native.py) regenerate the input hashes, check the stored comparisons and recompute these bounds without running Fortran. To repeat the full replay from the repository root with the pinned builds under `.build`, run

```sh
out=$(mktemp -d)
env -u PYTHONPATH OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    .venv/bin/python -m experiments.design.native --build .build > "$out/native.csv"
cmp "$out/native.csv" experiments/design/evidence/native.csv
```
