# Extending a saved operator

The examples below record an earlier choice of wire intervals. Antsolve can also change the grading at an existing end when a new wire meets it. The [checkpoint guide](checkpoints.md) covers method identity, extension and regeneration of older files.

[Reuse](../../antsolve/solvers/extension.py) extends a saved Galerkin or refined collocation factor. An unchanged structure can accept new drives directly. For a geometry change, the wire solver assembles its full continuation matrix once. It can factor just the Schur complement when the retained equations still match. A different wire kernel or a change to the quadrature of every retained interval can require fresh factors. See the [save and restart rules](checkpoints.md#what-gets-reused). The original NEC-2 route retains its historical continuation rules.

The deck adapter checks the method, frequency, ground, mesh and kernel controls and resolves saved loads. The extension compares the original report intervals after GE, including their actual endpoints and incident wires. A new branch can move an old vertex. Switching a ground connection can change the basis with zero added intervals. The numerical indices place all internal wires first, followed by both tangents of each patch. The reported count of added unknowns remains in deck numbering.

## Choosing the changed equations

* Each changed end selects the first or last child of its original interval. Moving an interval changes all its children and the expansions supported on them. With EK, a changed bend or junction can alter the elementary source kernel, including contributions from adjacent expansions.
* In collocation, a change to a source expansion can leave the old test equation intact. [Blocks](../../antsolve/kernels/extension.py) replaces just that column. Moving a test or changing its contact can require both a new row and a new column.
* In Galerkin, the same wire basis supplies trials and tests. For each changed index, suppress the old equation and coefficient, append a copy of the updated row and column, copy the corresponding drive, then return the solved coefficient at its original index. This costs two Schur unknowns per changed index. Only the needed matrix slices are gathered.
* [Galerkin wire pairs](../integration/paths.md) retain their own integration points when an unrelated conductor is added. A new cutoff crossing or a change in the length of the new wire cannot move those points. If the old model contains patches, a change to the shared wire-to-patch grid requires a fresh factorization. Suppressed faces remain constrained.
* A removed patch retains its ID. Constraints remove both old tangential equations and force zero current on that face. Added wires shift all retained patch indices. A new contact includes the wire endpoint and its expansion support.

## Checks

Run `python -m unittest tests.test_solver_extension tests.test_extension` from the checkout. The [tests](../../tests/test_solver_extension.py) compare a single drive and four simultaneous complex drives against a fresh solve. They record calls to the saved factor and check the order of the new LU. For a nine-interval dipole with sixteen internal wire coefficients, four new child segments give the following orders.

| Addition | Refined collocation | Galerkin |
| --- | ---: | ---: |
| Disconnected wire | 4 | 4 |
| Bend at the positive end | 5 | 6 |
| Same bend with EK | 6 | 8 |

Further cases cover a branch that shifts a vertex, connecting and disconnecting a ground image, and both directions of attachment between a wire and the [six-face cube](../../compatibility/patch_join). The removed-face reference solves only the surviving rows and columns.

An earlier twelve-case check on parallel wires found relative solution differences below 2.6 × 10⁻¹². It missed a more sensitive configuration with long intervals and offset wires. In the [299.8 MHz test](../../tests/test_solver_extension.py), adding a conductor of radius 1 µm produced a 14.55 Ω discrepancy between a restart and a fresh solve in dev11. With the analytical calculation the two solutions agree within the [test limits](../../tests/test_solver_extension.py). For the close pair alone the LU orders are 14 for the saved system and 3 for the addition, even with the slender wire. The separate mixed case exercises a change of the common panel count. Full assembly remains a cost on changed structures, and many simultaneous junction changes can make the Schur complement large.
