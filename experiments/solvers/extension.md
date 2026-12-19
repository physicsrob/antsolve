# Extending a saved operator

[Reuse](../../necneo/solvers/extension.py) extends a saved Galerkin or refined collocation factor. An unchanged structure can accept new drives directly. For a geometry change, the wire solver assembles its full continuation matrix once. It can factor just the Schur complement when the retained equations still match. A different wire kernel or a change to the quadrature of every retained interval can require fresh factors. See the [save and restart rules](checkpoints.md#what-gets-reused). The original NEC-2 route retains its historical continuation rules.

The deck adapter checks the method, frequency, ground, mesh and kernel controls and resolves saved loads. The extension compares the original report intervals after GE, including their actual endpoints and incident wires. A new branch can move an old vertex. Switching a ground connection can change the basis with zero added intervals. The numerical indices place all internal wires first, followed by both tangents of each patch. The reported count of added unknowns remains in deck numbering.

## Choosing the changed equations

* Each changed end selects the first or last child of its original interval. Moving an interval changes all its children and the expansions supported on them. With EK, a changed bend or junction can alter the elementary source kernel, including contributions from adjacent expansions.
* In collocation, a change to a source expansion can leave the old test equation intact. [Blocks](../../necneo/kernels/extension.py) replaces just that column. Moving a test or changing its contact can require both a new row and a new column.
* In Galerkin, the same wire basis supplies trials and tests. For each changed index, suppress the old equation and coefficient, append a copy of the updated row and column, copy the corresponding drive, then return the solved coefficient at its original index. This costs two Schur unknowns per changed index. Only the needed matrix slices are gathered.
* With the default Galerkin field rule, adding a conductor can change where the tests integrate the fields of all the existing conductors. Compare the old and new integration panels on each retained receiver. A change to a cutoff, extended kernel or ground breakpoint marks every basis function supported on that interval. If the global panel count changes, factor the complete system with any suppressed faces constrained as usual. These integration points have no effect on the antenna geometry or the reporting mesh.
* With [analytical edges](../integration/paths.md), two existing wires retain their own integration points when an unrelated source is added. The extension still accounts for changes to contacts, radii, basis functions and kernel masks. If the saved model contains patches, it also checks the common wire-to-patch grid.
* A removed patch retains its ID. Constraints remove both old tangential equations and force zero current on that face. Added wires shift all retained patch indices. A new contact includes the wire endpoint and its expansion support.

## Checks

Run `python -m unittest tests.test_solver_extension tests.test_extension` from the checkout. The [tests](../../tests/test_solver_extension.py) compare a single drive and four simultaneous complex drives against a fresh solve. They record calls to the saved factor and check the order of the new LU. For a nine-interval dipole with sixteen internal wire coefficients, four new child segments give the following orders.

| Addition | Refined collocation | Galerkin |
| --- | ---: | ---: |
| Disconnected wire | 4 | 4 |
| Bend at the positive end | 5 | 6 |
| Same bend with EK | 6 | 8 |

Further cases cover a branch that shifts a vertex, connecting and disconnecting a ground image, and both directions of attachment between a wire and the [six-face cube](../../compatibility/patch_join). The removed-face reference solves only the surviving rows and columns.

An earlier twelve-case check on parallel wires found relative solution differences below 2.6 × 10⁻¹². It missed a more sensitive configuration with long intervals and offset wires. In the [299.8 MHz test](../../tests/test_solver_extension.py), adding a conductor of radius 1 µm produced a 14.55 Ω discrepancy between a restart and a fresh solve in dev11. Both calculations now agree exactly in this case. The tests exercise global grading and local panel changes separately. Full assembly remains a cost on changed structures, and many simultaneous junction changes can make the Schur complement large.
