# What changed after the RC2 robustness survey

The [original measurements](README.md) describe RC2. Running the same
[controls](check.py) on the updated backend leaves one group of failures.
The simple ground reflection model still violates the passive power bound
for some low wires. Modern now identifies those results. It keeps the
ground model chosen by the caller.

## Checks on the combined solver

| Control | Observed behavior |
| --- | --- |
| [Duplicate conductor](../../../tests/test_solver_geometry_guard.py) | Modern rejects 11 + 11 and 11 + 12 cuts before assembly. The earlier unequal case returned 111 million A. |
| [Tap on a dipole](README.md#1-validate-the-circuit-before-solving-it) | Modern locates the missing joint on 9, 11 and 39 cuts. The physical connection stays open. Ten cuts and a 5 + 5 split still agree. |
| [Low dipole](low-dipole.nec) | A 1% mesh target is met. `GN 0` still gives 8.742 mW into the air with 4.825 mW available. The warning gives both powers. At 60 cm it reports nonpositive input separately. |
| [Reversed wire](soil-gradients.md) | At 5 cm height the straight dipole’s sideways derivative is below `2e-18` Ω/m in both orders on 5, 10 and 15 cuts per arm. The independent skew-wire derivative check exercises a nonzero slope. |
| [Close wires and bends](../../../tests/test_solver_safeguards.py) | Moving one tip by 0.8 µm no longer silences the warning. Shifting a 45° inverted V by 1 m now changes impedance by less than `1e-11` Ω on rebuilt meshes. |
| [Size limits](../../../tests/test_solver_resource_guard.py) | A 512 MiB limit rejects the 5,120-interval finite-soil example before a 3.52 GiB allocation. The 400 MiB free-space operator fits using block assembly. The probe stops before either assembly. |

The [air-power diagnostic](../../../docs/design.md#check-the-numerical-result-separately)
tests an inequality. It cannot measure soil absorption. The automatic
screen can miss a narrow lobe. Mesh stability, the absence of a warning
and the sign of the power excess each answer different questions.

The paired [Sommerfeld wire calculation](soil-gradients.md) changes a
forward field as well as its derivative. At an actual table transition,
check the proposed geometry step in both directions. To restart, see
[which systems need a new `WG`](../checkpoints.md#which-file-belongs-to-which-solver).

## Scope of the comparison

* Preflight of [192 archived programs](../modern/README.md#public-models)
  found the same two duplicate-conductor rejections. Three programs
  reported a missing joint, `xnec2c-1563d467e1911612`,
  `xnec2c-387696cb9377cd04` and `xnec2c-f0165dd9d9ade3bf`. The check
  counted all 3,615 scheduled actions without assembling a matrix.
* The [soil check](public_soil.py) repeated the 66 drives without
  radial screens in the [original sample](evidence/public-soil.csv).
  All 37 `GN 0` rows and 24 of 29 `GN 2` rows matched to the precision
  recorded. In the [five changed rows](evidence/paired-soil-changes.csv)
  the upward fraction moved by at most 0.000161 percentage points.
  Across the 34 programs the largest fraction was 89.06%. The set of
  warning categories per case was unchanged. The 165 other drives use
  radial screens and were outside this check.
* The [straight-wire controls](reference.py) reproduced the [recorded
  numbers](evidence/straight.csv) for all three methods. The [sequence
  test](sequences.py) reproduced the [parsing totals and reuse
  counts](evidence/reuse.json) from 32,000 draws. This includes repeat observations,
  saves and changes to the drive.
* [Deck-wide action limits](../../../docs/backend.md#program-and-results)
  also apply to compatibility mode. The existing 100,000 limit applies
  per trigger. The new default of 1,000,000 applies across `NX` jobs.
  Set `max_actions=None` in Python to remove the aggregate cap. The
  [matrix limit](../../../docs/solver-interface.md#how-modern-integrates-the-field)
  applies only to Modern and bounds a single main allocation.

Run the focused tests first. The last command below keeps the original
physical assertion visible and is expected to exit with status 1 until
the reflection model itself satisfies it.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest tests.test_solver_geometry_guard tests.test_solver_power_guard \
    tests.test_solver_soil_gradients tests.test_solver_resource_guard \
    tests.test_solver_safeguards tests.test_solver_checkpoint_identity
python -m experiments.solvers.robustness.check --check --case sensitivity \
    --case geometry --case tap --case corners --case repeat
python -m experiments.solvers.robustness.check --check --case power
```
