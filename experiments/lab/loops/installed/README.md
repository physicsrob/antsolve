# How far did the static correction move the block?

The installed placement example initially failed the comparison with the
[previous four steps](../../../joint/rotation/surface/design.csv). At
the start, the added reactance changed by about 3.6 µΩ. The resulting
Newton step changed by 33 nm. At the final step the placement differed
by **23 nm**. Both positions round to 6.55 mm.

## Reproducing the difference

[The placement control](../place.py) repeats the search using forward
differentiation. Switching off the static correction reproduces the
[previous trajectory](previous.csv). To check the corrected solution we
calculate the same static limit a second way.

1. Assemble the ordinary uncorrected operator in air at a wavenumber of
   $10^{-8}$ per metre. Its real magnetic coupling block $K$ gives the
   static limit for these bodies. Both media contribute once.
2. Write the signed edge differences of vertex potentials as columns.
   Drop a potential to remove the arbitrary constant. Use a QR
   decomposition to form an orthonormal basis $Q$ for the remaining
   columns.
3. Subtract $Q(Q^T K Q)Q^T$ from the upper right block of the actual
   operator and add it to the lower left. These tests use fixed
   material properties. The production calculation integrates static
   moments directly and uses a grounded graph Laplacian.

The two paths share the panel quadrature and the linear solver.
The [installed check](../../../../tests/joint/check_installed.py)
compares the package's reverse gradients against the saved forward
tangents with the existing numerical tolerances. All original
uncorrected studies retain their own inputs and records.

## Does the design still work?

The target is 4.50 ± 0.05 Ω of added feed reactance. At the final
position the [search](projected.csv) gives 4.500009 Ω. Holding that
position fixed, the [finer surface calculation](fine.csv) gives
4.486462 Ω. The [independent volume calculation](volume.csv) gives
4.477715 Ω with 24 cells per side and 4.474480 Ω with 16. The
difference between these models is much larger than the change in
the search trajectory.

The same projection supplies the [two-block](blocks.csv) and
[wall](wall.csv) guide controls. We compared the quantities below with
the earlier [volume solution for two blocks](../../../assembly/volume/README.md)
and [wall volumes](../../../field/slab/README.md) at identical positions.

| Calculation | Added impedance | Heat | Impedance slope with clearance |
| --- | ---: | ---: | ---: |
| Two blocks | 0.163% | 0.053% in A, 0.017% in B | — |
| Wall in free space | 0.261% | 0.316% | 0.097% |
| Wall over soil | 0.262% | 0.316% | 0.092% |

The limits are 1% for impedance and heat and 3% for the slope. These
comparisons cover the guide quantities listed here. The full original
matrix of other placements, gradients and refinements remains in the
[assembly](../../../assembly/README.md) and [field](../../../field/README.md)
studies. It has not been recomputed with the new operator.

## Reproduce

From the checkout root, `python -B -S -m experiments.lab.loops.guides`
checks the saved steps, powers and volume comparisons. Use a C++17
compiler, PyTorch, NumPy and SciPy to generate the controls. The quoted
travel gives the wheel's selected position to the printed precision.
Use a fresh output directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.lab.loops.place "$out/design"
python -m experiments.joint.reference.study fine "$out/volume.csv" --design-mm 6.548137989350771
python -m experiments.lab.loops.pair "$out/blocks.csv"
python -m experiments.lab.loops.wall "$out/wall.csv"
python -I tests/joint/check_installed.py dist/*.whl --placement --assemblies --fields
```
