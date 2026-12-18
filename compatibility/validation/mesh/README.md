# Finding power errors in a wire antenna

**Local checks can identify where a solution violates power balance. They cannot tell us, on their own, which segment to split next.** Keep them as diagnostics. Preserve the user's mesh for NEC-2 compatibility.

On the [7.1 MHz doublet](../log.md#ladder-line-on-a-doublet) with 10 cm feeder spacing and 1 m segments, the fields carry **122.82%** of the power supplied by the drive. A box around the two upper bends contains only passive wire, yet the net outward power is 30.85 µW. The largest positive contribution in a separate calculation of the wire equation occurs on the first metre of each **arm**, right at those bends. Halving those two segments gives 111.58% and 13.80 µW. Halving the two arm tips gives 122.84%. Adding an electrical connection between the upper terminals would change the antenna.

## Which checks answer which questions?

| Question | What we measured | What follows |
|---|---|---|
| Does the antenna balance power? | [Full sphere and two exterior surfaces](laws.md) | The doublet has a 24.67 µW surplus. NEC-2's printed efficiency is 100% because it subtracts modeled losses. |
| Where does that surplus appear? | [Signed power through boxes](results.md#what-the-boxes-tell-us) and [nested boundaries](cuts.md) | The upper bends stand out. Shift the surfaces and repeat the integration before blaming a particular part of the antenna. |
| Which part of the numerical calculation accounts for it? | [Independent line work and a first-principles derivation](theory.md) | The fields between segment centers account for almost all the excess. Positive and negative contributions can cancel. |
| Can shorter segments enforce the entire metal boundary condition? | [Both tangent directions on fixed rings](thin-wire.md) | At a feeder ring the finest trial retained 0.645 V/m around the wire and 0.00000130 V/m along it. An axial filament alone cannot cancel a field around its own axis with other currents fixed. |
| Will the largest violation pick a useful split? | [93 single choices and all 972 pairs](results.md) | The surface electric-field rule picked the worst first split on the doublet. The absolute power-flow rule picked the best there and the worst on three other antennas. |
| Does keeping the sign help? | [A second frequency](signed.md) and [another split](repeat.md) | Four of five first choices were best. They matched the previous winners. Recomputing the rule on those meshes made four of five balances worse. |
| Can a good ratio validate a source or an impedance? | [Drive width and sampling controls](drive.md) | Even over the same physical width, dividing the voltage differently can reverse which mesh appears to be closer to a fine comparison. |
| Can an optimizer trust a correct derivative? | [Routed doublet design and gradient checks](design.md) | The derivative agrees with finite differences on each mesh. Its value changes by 31% across meshes at 7.1 MHz. |
| Does changing the field tests help? | [Integrated testing on the same current functions](../../../experiments/galerkin/README.md) | Impedance became much less sensitive to cuts at the drive. The global balance masked a substantial local discrepancy at the upper bends. |

The [field tests](laws.md) follow Maxwell's equations and the [PEC boundary condition](prediction.md#two-physical-tests). The rule “split the span with the largest error” is a separate hypothesis. A check in empty air can pass even with deliberately wrong currents. A power ratio near one can conceal large opposing errors. A local rule can correctly predict a small change's direction and still overshoot when a segment is halved.

## Implications for the backend

1. **Keep physical inputs and numerical choices separate.** Preserve actual joints, both feed conductors, the driven interval, polarity and integrated voltage. Store segment assignments and drive weights alongside each solution. The [design proposal](design.md) illustrates how to retain those facts across meshes.
2. **Report signed measurements and their scope.** For unloaded perfect conductors in free space, compare accepted power with the integrated field. Around a passive junction the net outward real power should vanish. Around the drive subtract accepted power. Repeat with different quadrature orders and box sizes. Losses, earth and incident fields require their own power terms.
3. **Try a change before accepting it.** Re-solve, retain the previous mesh and compare both local and global balances, impedance and complex radiation. If the results disagree, report the disagreement. These experiments establish no universal tolerance, stopping rule or physical reference impedance.
4. **Hold the mesh fixed while differentiating.** Recheck the solution, objective and derivatives after remeshing. Keep automatic refinement and changes to the source or kernel outside the historical path.

## Scope and reproduction

These are research controls, separate from [qualification](../../../docs/qualification.md). The five familiar antennas include four [existing decks](../../../benchmarks/models/) and the previously studied doublet. No personal antenna files were used. The [original protocol](protocol.md), [coarse predictions](prediction.md), [signed follow-up](signed.md) and [second step](repeat.md) identify what was known at each decision. The direct trial counts share those five geometries. They do not measure performance over a population of antennas.

Use the repository root with NumPy and PyTorch installed. The archived runs used Python 3.12.3, NumPy 2.5.5 and CPU PyTorch 2.13.0 on one numerical thread. The last digits can vary across environments. Set `PY` to the workspace interpreter when using a linked worktree. Run the fast checks first.

```sh
PY=${PY:-.venv/bin/python}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$PY" -m unittest discover -s tests -t . -p 'test_mesh*.py'
"$PY" -m compatibility.validation.mesh.route
```

The experiments write to a new directory. Compare its files with the [archived CSVs](evidence/). The ordinary predictions use original meshes only. The evaluator has no prediction input. The signed evaluation defaults to the recorded predictions. The second-step experiment always reads the frozen orderings. The scripts may take several minutes on one CPU.

```sh
out=$(mktemp -d)
m=compatibility.validation.mesh
"$PY" -m "$m.predict" > "$out/predictions.csv"
"$PY" -m "$m.evaluate" > "$out/outcomes.csv"
"$PY" -m "$m.compare" --evidence "$out" > "$out/comparisons.csv"
"$PY" -m "$m.regions" > "$out/regions.csv"
"$PY" -m "$m.laws" "$out"
"$PY" -m "$m.thin_wire" > "$out/thin-wire.csv"
"$PY" -m "$m.cuts" > "$out/cuts.csv"
"$PY" -m "$m.drive" > "$out/drive.csv"
"$PY" -m "$m.sensitivity" > "$out/sensitivity.csv"
"$PY" -m "$m.theory" "$out"
"$PY" -m "$m.signed" predict > "$out/signed-predictions.csv"
"$PY" -m "$m.signed" evaluate > "$out/signed-outcomes.csv"
"$PY" -m "$m.repeat" predict > "$out/repeat-predictions.csv"
"$PY" -m "$m.repeat" evaluate > "$out/repeat-outcomes.csv"
```

Optional [historical check](drive.md#historical-check) with the pinned native builds under `.build/reference` and `.build/printed` in the original workspace, or set `BUILD` to their parent.

```sh
"$PY" -m "$m.replay" --build "${BUILD:-.build}" > "$out/replay.csv"
```

The 59 generated inputs on each of two Fortran programs passed all 118 historical comparisons. That agreement includes the power errors. The study changes no production code.
