# Why the selected doublet's guide slope changed

At 28.4 MHz one pair of segments crosses the historical kernel's one-wavelength KH switch. Halving the guide perturbation from 400 to 200 µm increased the discrepancy against autograd from 1.92% to 3.84% for the intact drive and from 1.91% to 3.82% for the split drive. Both intervals contain nearly the same gain jump. The pair stays on the same branch throughout the [frozen search](evidence/training.csv).

This follow-up investigates the [original differences](evidence/derivatives.csv) after seeing them. It uses only the 4× mesh at step 13, with 10 m arms and guide x = 1 m. The [protocol](protocol.md), search and rankings stand.

## A prediction from the geometry

In [rebuild order](rebuild.py), segments 29 and 144 are the 29th piece of the left arm and the 28th of the lower positive-y feeder, counting from one. Their horizontal x separation in metres is

```text
dx = (28.5 / 40) arm + 3 + (27.5 / 36) (guide_x − 3)
r  = sqrt(dx² + 0.10² + 6.125² + 0.001²)
```

The last term accounts for the observation wire's radius. At selection, r is 1.00000710436 wavelengths at 28.4 MHz. Solving for r = 299.8 / 28.4 m places the boundary **120.550 µm below the selected guide** or **129.245 µm below the selected arm length** when varying one coordinate at a time.

At or beyond KH the [electric field calculation](../../antsolve/kernels/electric.py) replaces the segment by a lumped current element. Its sine-current response vanishes. The [probe](switch.py) checks the projected sine response in both directions against the geometric prediction. It also checks all direct and image distances at both endpoints. Only those two directed interactions switch, both direct. Neither lower band crosses KH.

## The jump accounts for the slope discrepancy

The table gives central slopes of the three-band mean linear gain per metre. The 130, 125 and 120 µm checks bracket the predicted transitions. At 125 µm only the guide crosses. At 120 µm both slopes return close to autograd.

| Drive | Coordinate | Autograd | 200 µm | 130 µm | 125 µm | 120 µm | 100 µm |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Intact | Guide | −0.0195882 | −0.0203395 | −0.0207441 | −0.0207902 | −0.0195881 | −0.0195882 |
| Split | Guide | −0.0207105 | −0.0215024 | −0.0219293 | −0.0219767 | −0.0207100 | −0.0207115 |
| Intact | Arm | 0.2126225 | 0.2118711 | 0.2114665 | 0.2126224 | 0.2126224 | 0.2126224 |
| Split | Arm | 0.2241865 | 0.2233942 | 0.2229677 | 0.2241864 | 0.2241865 | 0.2241864 |

For each band, `excess_gain` in the [measurements](evidence/switch.csv) is the gain at +h minus the gain at −h minus 2h times the selected autograd slope. Its absolute value stays below 1.1×10⁻⁹ at 7.1 and 14.2 MHz and below 2.7×10⁻¹¹ at 28.4 MHz when the pair stays on one branch.

To measure the jump independently, the rows with nonzero `center_offset_m` straddle the predicted boundary at 28.4 MHz. For the gain difference Δ(h) across that boundary, 2Δ(10 nm) − Δ(20 nm) cancels the first-order slopes on either side. Both coordinates give about −9.016×10⁻⁷ intact and −9.507×10⁻⁷ split. Dividing by three bands and by 2h predicts a guide slope error of −0.000751 and −0.000792 per metre at 200 µm, respectively. The observed errors are −0.000751 and −0.000792. Smaller residuals may include roundoff and adaptive quadrature effects. This check does not establish smoothness elsewhere.

## Effect on the decision

The guide crossing lies outside the search box. The arms stayed at 10 m throughout the search, above their feasible crossing. Both derivative estimates favor the same bounds. In the [4× replay](evidence/transfer.csv), the selected design beat the first move by 0.03776024 intact and 0.03987142 split. Both margins exceed the measured mean-score jump by more than 100,000 times. This finding concerns the numerical decision on these meshes.

Reproduce from the repository root with one CPU thread.

```sh
out=$(mktemp -d)
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  .venv/bin/python -m experiments.design.switch > "$out/switch.csv"
cmp "$out/switch.csv" experiments/design/evidence/switch.csv
```
