# Capability audit on shared antenna examples

The [per-deck audit](coverage.csv) asks whether each solver completes a whole program and returns the requested products. It complements the [113-case replay](README.md#replay-on-existing-inputs). Read the **shared_nec2** column to see what collocation can reproduce through the same checkout interfaces as Galerkin. A normal `NEC2()` call on original cuts uses the installed executor. This audit forces the checkout calculation.

The fixed inventory has **83 bounded decks, 164 actions and 56,520 observation points** in the installed path. Its 70 connection rows count terminals on each result, including reused observations. Four coupling pairs and 13 output files are checked. Run `python -m experiments.solvers.coverage --summary` to group the recorded successes by feature, or filter the CSV for the exact cases and refusal reasons.

## What the counts mean

* An `ok` requires all actions and output checks for a deck. `unsupported` gives the first explicit refusal. For example, a job with wire-to-patch contacts and a coupling request may be rejected for the contacts alone. That row cannot establish whether the solver supports coupling in isolation. `failed` means calculation or comparison failed and needs investigation.
* Each feature counts complete decks containing the feature. Counts overlap. One 20-action guide deck contributes once to each applicable row. These are regression examples, so a success fraction here estimates neither physical accuracy nor compatibility across unseen antennas.
* The two `excluded` rows are the 361-unknown FUNET Tonna array and the 552-unknown four-stack. The script parses the candidates first and limits each program to 320 simultaneous unknowns, 24 actions and 4,096 requested point samples. The reported point count uses the returned coordinates after any horizon clipping. Both internal cuts and input dialect are held fixed for the three runs.

## Examples and boundaries

The audit lists all 39 [public numerical reconstructions](../../compatibility/models/README.md) and preserves their original job boundaries. It adds the six [network benchmarks](../../benchmarks/networks/free), selected [wire benchmarks](../../benchmarks/models) and small inputs from [existing regression tests](../../tests). The [case generator](coverage.py) identifies the source for each control. It omits personal layouts, outside downloads, reserved qualification data, large reflector sweeps and duplicate fixed/free serializations of the same benchmark.

| Feature | Example that isolates it |
| --- | --- |
| Free space, perfect ground, reflection coefficients and Sommerfeld ground | UDel wires, `wire/manual3_g0` and `wire/horizontal_g2` |
| Screens and field modes | `ground/rp0` with near E and H, `ground/wave` for RP 1, `ground/rp2` through `ground/rp6` for cliffs and screens |
| LD 0 through 5 | The seven-segment `load/` cases include replacement of the active group |
| Voltage, receiving and discontinuity | `schedule/reuse`, three `receive/` polarizations with PT 2 and the `wire/ex5` impedance sweep |
| EK, KH, NT, TL and CP | `wire/kernel`, `wire/cutoff`, `schedule/circuit`, `schedule/cancel` and three ordered drives in `schedule/coupling` |
| SP, SM, SC and attachments | UDel patches, guide 6, a closed cube with a connected wire and a separate pair of dipoles beside a cube |
| WG, GF and output files | Write, reload, extend and attach to a saved cube in `save/`. Plot checks include fort.8 and PLTDAT.NEC across NX. |

The numerical feature tags use resolved actions. A cancelled load contributes no entry to a later action. Geometry and file-control tags identify actual cards in these intact programs. `sweep` includes grouped frequency or incidence actions. `reuse` means another observation of the same solution, and `redrive` means a new excitation on existing factors.

## Comparison rules

Both calculations must preserve ordered executions, reuse, reporting geometry, source identity and voltage, terminal addresses, network declarations, CP pair order, field coordinates, array shapes and finite physical values. This includes currents, charges, losses, radiation patterns and receiving or impedance summaries. The installed path also undergoes these shape, finiteness and product checks.

For shared NEC-2, compare unrounded quantities to the installed path at relative tolerance 10⁻⁹ and absolute tolerance 10⁻¹² in each quantity's units, or 10⁻²⁰ C/m for line charge. Require exact untimed listings and exact output bytes. For Galerkin, the [independent reader](../../compatibility/surface_reports.py) checks table identities, widths, labels and row counts. Receiving normalization factors and the number of small-pivot warnings can depend on the calculated currents or admittance. The [plot reader](../../compatibility/plot_reports.py) checks numerical records against each solver's own listing, then the audit compares coordinates and selection order. Saved factor files must match the last WG product, decode successfully and reconstruct a finite matrix.

## Reproduction

From a checkout with CPU PyTorch and NumPy, run

```sh
export PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.test_solver_coverage
python -m experiments.solvers.coverage --check
python -m experiments.solvers.coverage --summary
```

After a capability change, generate a fresh CSV with `python -m experiments.solvers.coverage > new-coverage.csv`. Review the changes before replacing the checked-in file. The [negative controls](../../tests/test_solver_coverage.py) exercise displaced samples, truncated or nonfinite arrays, terminal and CP reordering, broken reuse and damaged output files.
